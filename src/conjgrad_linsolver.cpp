#include "conjgrad_linsolver.h"
#include "group_struct.h"
#include "norm_ops.h"
#include "psqmr.h"
#include <RcppArmadillo.h>
#include <algorithm>
#include <cmath>
#include <vector>
using namespace Rcpp;
using namespace arma;
// [[Rcpp::depends(RcppArmadillo)]]

namespace {

// The active part of the generalized Jacobian of the prox. The Newton matrix is
// I + A_J M A_J^T, where J holds the active columns (those with a nonzero
// prox1u entry, in a group that survives the group-level shrinkage) and M has
// one block per group:
//
//   M_G = sig * ((1 - shrink) * I + shrink * v v^T),   |v| = 1.
//
// Its square root M_G^{1/2} = scale * I + dir dir^T is just as cheap to apply.
// Every solver below works with D = A_J M^{1/2}, for which the Newton matrix
// is I + D D^T, so D needs no columns beyond the active ones.
struct ActiveSet {
  std::vector<uword> cols;      // column ids into A, group by group
  std::vector<double> dir;      // one entry per active column
  std::vector<double> scale;    // one entry per active group
  std::vector<uword> grp_start; // offsets into cols; one past the end is last

  uword num_cols() const { return cols.size(); }
  uword num_groups() const { return scale.size(); }

  // Overwrites each column of W with M^{1/2} times it.
  void apply_root(mat &W) const {
    for (uword c = 0; c < W.n_cols; c++) {
      double *w = W.colptr(c);
      for (uword k = 0; k < num_groups(); k++) {
        double along = 0;
        for (uword j = grp_start[k]; j < grp_start[k + 1]; j++) {
          along += dir[j] * w[j];
        }
        for (uword j = grp_start[k]; j < grp_start[k + 1]; j++) {
          w[j] = scale[k] * w[j] + along * dir[j];
        }
      }
    }
  }
  vec root_times(vec w) const {
    apply_root(w);
    return w;
  }

  // Overwrites a symmetric V with M^{1/2} V M^{1/2}. Reads and writes only the
  // rows from the start of each column's own group down.
  void apply_root_both_sides(mat &V) const {
    uword size = V.n_rows;
    vec combined(size);
    for (uword k = 0; k < num_groups(); k++) {
      uword first = grp_start[k], last = grp_start[k + 1];
      std::fill(combined.begin() + first, combined.end(), 0.0);
      for (uword c = first; c < last; c++) {
        double *v = V.colptr(c);
        for (uword l = k; l < num_groups(); l++) {
          double along = 0;
          for (uword j = grp_start[l]; j < grp_start[l + 1]; j++) {
            along += dir[j] * v[j];
          }
          for (uword j = grp_start[l]; j < grp_start[l + 1]; j++) {
            v[j] = scale[l] * v[j] + along * dir[j];
          }
        }
        for (uword j = first; j < size; j++) {
          combined[j] += dir[c] * v[j];
        }
      }
      for (uword c = first; c < last; c++) {
        double *v = V.colptr(c);
        for (uword j = first; j < size; j++) {
          v[j] = scale[k] * v[j] + dir[c] * combined[j];
        }
      }
    }
  }
};

ActiveSet find_active_set(const arma::vec &u, double lam1, double lam2,
                          const GroupStruct &gs, double sig) {
  vec prox1u = proximal_l1(u, lam1);

  ActiveSet active;
  active.grp_start.push_back(0);
  for (uword k = 0; k < gs.num_group; k++) {
    double grp_norm = gs.norm_of(prox1u, k);
    double radius = lam2 * gs.weight(k);
    if (grp_norm <= radius) {
      continue;
    }
    // radius < grp_norm, so shrink < 1 and both square roots are safe.
    double shrink = radius / grp_norm;
    double scale = std::sqrt(sig * (1 - shrink));
    double dir_scale = std::sqrt(std::sqrt(sig) - scale) / grp_norm;

    for (uword e = gs.start(k); e < gs.end(k); e++) {
      uword col = gs.elem_ids(e);
      if (prox1u(col) != 0) {
        active.cols.push_back(col);
        active.dir.push_back(dir_scale * prox1u(col));
      }
    }
    active.scale.push_back(scale);
    active.grp_start.push_back(active.cols.size());
  }
  return active;
}

// A set of columns of A, which are read in place.
class DenseColumns {
public:
  DenseColumns(const mat &A, const std::vector<uword> &cols)
      : A(A), cols(cols) {}

  uword num_cols() const { return cols.size(); }

  vec times(const vec &w) const {
    vec out = zeros(A.n_rows);
    for (uword j = 0; j < cols.size(); j++) {
      add_column(j, w[j], out.memptr());
    }
    return out;
  }
  vec trans_times(const vec &r) const {
    vec out(cols.size());
    for (uword j = 0; j < cols.size(); j++) {
      out[j] = dot_column(j, r);
    }
    return out;
  }
  double dot_column(uword j, const vec &r) const {
    return dot(A.col(cols[j]), r);
  }
  void add_column(uword j, double weight, double *out) const {
    vec target(out, A.n_rows, false, true);
    target += weight * A.col(cols[j]);
  }
  mat gram() const {
    mat AJ = copy();
    return AJ.t() * AJ;
  }
  // Inner products of these columns (rows of the result) with other ones.
  mat cross(const DenseColumns &other) const {
    mat out(cols.size(), other.cols.size());
    mat B = other.copy();
    // In blocks, so that no copy of all the columns is needed.
    const uword width = 256;
    for (uword start = 0; start < cols.size(); start += width) {
      uword end = std::min<uword>(start + width, cols.size());
      std::vector<uword> block(cols.begin() + start, cols.begin() + end);
      out.rows(start, end - 1) = DenseColumns(A, block).copy().t() * B;
    }
    return out;
  }
  // Roughly how much work the two functions above are, on one scale.
  double gram_work() const { return 0.5 * A.n_rows * num_cols() * num_cols(); }
  double cross_work(const DenseColumns &other) const {
    return 1.0 * A.n_rows * num_cols() * other.num_cols();
  }

private:
  mat copy() const { return A.cols(uvec(cols)); }

  const mat &A;
  const std::vector<uword> &cols;
};

// A_J M A_J^T, by way of D itself. Skips DenseColumns, whose copy of A_J would
// be one more large block to fill.
mat outer(const mat &A, const ActiveSet &active) {
  uword n = A.n_rows;
  mat D(n, active.num_cols());
  vec combined(n);
  for (uword k = 0; k < active.num_groups(); k++) {
    uword start = active.grp_start[k], end = active.grp_start[k + 1];
    combined.zeros();
    for (uword j = start; j < end; j++) {
      combined += active.dir[j] * A.col(active.cols[j]);
    }
    for (uword j = start; j < end; j++) {
      D.col(j) =
          active.scale[k] * A.col(active.cols[j]) + active.dir[j] * combined;
    }
  }
  return D * D.t();
}

class SparseColumns {
public:
  SparseColumns(const sp_mat &A, const std::vector<uword> &cols)
      : A(A), cols(cols) {
    A.sync();
  }

  uword num_cols() const { return cols.size(); }

  uword nnz() const {
    uword total = 0;
    for (uword col : cols) {
      total += A.col_ptrs[col + 1] - A.col_ptrs[col];
    }
    return total;
  }

  // Number of updates gram() makes.
  double gram_updates() const {
    std::vector<uword> row_nnz(A.n_rows, 0);
    double total = 0;
    for (uword col : cols) {
      for (uword e = A.col_ptrs[col]; e < A.col_ptrs[col + 1]; e++) {
        total += ++row_nnz[A.row_indices[e]];
      }
    }
    return total;
  }

  // Number of updates outer() makes for the columns one by one.
  double outer_updates() const {
    double total = 0;
    for (uword col : cols) {
      double size = A.col_ptrs[col + 1] - A.col_ptrs[col];
      total += 0.5 * size * size;
    }
    return total;
  }

  vec times(const vec &w) const {
    vec out = zeros(A.n_rows);
    for (uword j = 0; j < cols.size(); j++) {
      add_column(j, w[j], out.memptr());
    }
    return out;
  }

  vec trans_times(const vec &r) const {
    vec out(cols.size());
    for (uword j = 0; j < cols.size(); j++) {
      out[j] = dot_column(j, r);
    }
    return out;
  }
  double dot_column(uword j, const vec &r) const {
    double total = 0;
    for (uword e = A.col_ptrs[cols[j]]; e < A.col_ptrs[cols[j] + 1]; e++) {
      total += A.values[e] * r[A.row_indices[e]];
    }
    return total;
  }
  void add_column(uword j, double weight, double *out) const {
    for (uword e = A.col_ptrs[cols[j]]; e < A.col_ptrs[cols[j] + 1]; e++) {
      out[A.row_indices[e]] += weight * A.values[e];
    }
  }

  // A_J^T A_J is generically dense even for a sparse A, so it is accumulated
  // straight into dense storage.
  mat gram() const {
    // The entries of A_J by row, in increasing order of column.
    std::vector<uword> row_start(A.n_rows + 1, 0);
    for (uword col : cols) {
      for (uword e = A.col_ptrs[col]; e < A.col_ptrs[col + 1]; e++) {
        row_start[A.row_indices[e] + 1]++;
      }
    }
    for (uword i = 0; i < A.n_rows; i++) {
      row_start[i + 1] += row_start[i];
    }
    std::vector<uword> row_end(row_start.begin(), row_start.end() - 1);
    std::vector<uword> entry_col(row_start.back());
    std::vector<double> entry_value(row_start.back());

    mat G = zeros(cols.size(), cols.size());
    for (uword j = 0; j < cols.size(); j++) {
      double *g = G.colptr(j);
      for (uword e = A.col_ptrs[cols[j]]; e < A.col_ptrs[cols[j] + 1]; e++) {
        uword row = A.row_indices[e];
        double a = A.values[e];
        entry_col[row_end[row]] = j;
        entry_value[row_end[row]] = a;
        row_end[row]++;
        // Only columns up to j are filled in so far: the upper triangle.
        for (uword f = row_start[row]; f < row_end[row]; f++) {
          g[entry_col[f]] += a * entry_value[f];
        }
      }
    }
    return symmatu(G);
  }

  mat cross(const SparseColumns &other) const {
    mat out(cols.size(), other.cols.size());
    vec b = zeros(A.n_rows);
    for (uword k = 0; k < other.cols.size(); k++) {
      other.add_column(k, 1, b.memptr());
      out.col(k) = trans_times(b);
      for (uword e = A.col_ptrs[other.cols[k]];
           e < A.col_ptrs[other.cols[k] + 1]; e++) {
        b[A.row_indices[e]] = 0;
      }
    }
    return out;
  }
  double gram_work() const { return gram_updates(); }
  double cross_work(const SparseColumns &other) const {
    return 1.0 * nnz() * other.num_cols();
  }

  // A_J M A_J^T, as the sum over groups of scale^2 A_G A_G^T and a rank-one
  // term, neither of which fills in more than the rows A_G touches.
  mat outer(const ActiveSet &active) const {
    mat V = zeros(A.n_rows, A.n_rows);
    vec combined = zeros(A.n_rows);
    std::vector<char> seen(A.n_rows, 0);
    std::vector<uword> rows;
    for (uword k = 0; k < active.num_groups(); k++) {
      double scale = active.scale[k];
      double dir_sq = 0;
      rows.clear();
      for (uword j = active.grp_start[k]; j < active.grp_start[k + 1]; j++) {
        dir_sq += active.dir[j] * active.dir[j];
        uword start = A.col_ptrs[cols[j]], end = A.col_ptrs[cols[j] + 1];
        for (uword e = start; e < end; e++) {
          uword row = A.row_indices[e];
          if (!seen[row]) {
            seen[row] = 1;
            rows.push_back(row);
          }
          double *v = V.colptr(row);
          double a = scale * scale * A.values[e];
          // Row indices are sorted, so this visits the upper triangle only.
          for (uword f = start; f <= e; f++) {
            v[A.row_indices[f]] += a * A.values[f];
          }
        }
        add_column(j, active.dir[j], combined.memptr());
      }
      // (scale I + d d^T)^2 = scale^2 I + (2 scale + |d|^2) d d^T
      double weight = 2 * scale + dir_sq;
      for (uword row : rows) {
        double *v = V.colptr(row);
        double a = weight * combined[row];
        for (uword other : rows) {
          if (other <= row) {
            v[other] += a * combined[other];
          }
        }
      }
      for (uword row : rows) {
        combined[row] = 0;
        seen[row] = 0;
      }
    }
    return symmatu(V);
  }

private:
  const sp_mat &A;
  const std::vector<uword> &cols;
};

mat outer(const sp_mat &A, const ActiveSet &active) {
  return SparseColumns(A, active.cols).outer(active);
}

DenseColumns columns(const mat &A, const std::vector<uword> &cols) {
  return DenseColumns(A, cols);
}
SparseColumns columns(const sp_mat &A, const std::vector<uword> &cols) {
  return SparseColumns(A, cols);
}

// Makes sure that the cache holds the given columns.
template <typename MatType>
void add_to_cache(const MatType &A, const std::vector<uword> &cols,
                  GramCache &cache) {
  cache.slot.resize(A.n_cols, -1);
  std::vector<uword> added;
  for (uword col : cols) {
    if (cache.slot[col] < 0) {
      added.push_back(col);
    }
  }
  if (!added.empty()) {
    auto wanted = columns(A, cols);
    auto fresh = columns(A, added);
    uword size = cache.size() + added.size();
    // Start over if that is less work, or if the cache holds many columns that
    // are no longer in use.
    if (cache.size() == 0 || size > 1.25 * cols.size() + 200 ||
        columns(A, cache.cols).cross_work(fresh) + fresh.gram_work() >
            wanted.gram_work()) {
      for (uword col : cache.cols) {
        cache.slot[col] = -1;
      }
      cache.G.reset(); // before gram(), to keep the peak memory use down
      cache.cols = cols;
      cache.G = wanted.gram();
      for (uword j = 0; j < cols.size(); j++) {
        cache.slot[cols[j]] = j;
      }
      return;
    }
    uword old = cache.size();
    mat border = columns(A, cache.cols).cross(fresh);
    if (size > cache.G.n_rows) {
      uword room = std::min<uword>(size + size / 8, A.n_cols);
      cache.G.resize(room, room);
    }
    cache.G.submat(0, old, old - 1, size - 1) = border;
    cache.G.submat(old, 0, size - 1, old - 1) = border.t();
    cache.G.submat(old, old, size - 1, size - 1) = fresh.gram();
    for (uword col : added) {
      cache.slot[col] = cache.cols.size();
      cache.cols.push_back(col);
    }
  }
}

// (I + A_J M A_J^T) r. Each group is multiplied by A_G^T, M_G and A_G in turn,
// while its columns are still in the processor's cache, so that A_J has to come
// from memory once and not twice.
template <typename Columns>
vec newton_times(const Columns &AJ, const ActiveSet &active, const vec &r) {
  vec out = r;
  std::vector<double> w(active.num_cols());
  for (uword k = 0; k < active.num_groups(); k++) {
    uword start = active.grp_start[k], end = active.grp_start[k + 1];
    double along = 0, dir_sq = 0;
    for (uword j = start; j < end; j++) {
      w[j] = AJ.dot_column(j, r);
      along += active.dir[j] * w[j];
      dir_sq += active.dir[j] * active.dir[j];
    }
    // (scale I + d d^T)^2 = scale^2 I + (2 scale + |d|^2) d d^T
    double scale = active.scale[k];
    along *= 2 * scale + dir_sq;
    for (uword j = start; j < end; j++) {
      AJ.add_column(j, scale * scale * w[j] + along * active.dir[j],
                    out.memptr());
    }
  }
  return out;
}

// Solves V x = rhs for V = I + (a positive semidefinite matrix), of which only
// the lower triangle is read.
vec solve_spd(const mat &V, const vec &rhs) {
  vec x;
  // Skips the estimate of the condition number, which V rarely needs and which
  // costs a good part of the factorization. no_band is needed for correctness:
  // Armadillo's solver for banded matrices reads both triangles.
  if (solve(x, V, rhs,
            solve_opts::likely_sympd + solve_opts::fast +
                solve_opts::no_approx + solve_opts::no_band) &&
      x.is_finite()) {
    return x;
  }
  return solve(symmatl(V), rhs, solve_opts::likely_sympd);
}

// How many iterations of the iterative solver cost about as much as solving
// the reduced system directly, or 0 if trying it first is not worthwhile.
// Only a sparse A makes an iteration cheap enough to be worth a try.
int max_trial_iterations(const DenseColumns &) { return 0; }

int max_trial_iterations(const SparseColumns &AJ) {
  double k = AJ.num_cols();
  // In units of one update of a sparse product. An entry of the factorization
  // is much cheaper, since it runs in BLAS.
  double iteration = 2.0 * AJ.nnz() + 10 * k;
  double direct = AJ.gram_updates() + k * k + k * k * k / 100;
  return direct < 5 * iteration ? 0 : std::min(500.0, direct / iteration);
}

// The same, for iterations on the n x n system in place of forming it.
int max_trial_iterations_on_rows(const DenseColumns &, double) { return 0; }

int max_trial_iterations_on_rows(const SparseColumns &AJ, double n) {
  double iteration = 2.0 * AJ.nnz() + 10 * n;
  double direct = AJ.outer_updates() + n * n + n * n * n / 100;
  return direct < 5 * iteration ? 0 : std::min(500.0, direct / iteration);
}

// The same, for iterations that multiply by a cached Gram matrix of k columns.
// By operation counts it would be k / 6, but a factorization makes much better
// use of the processor than such a product, which waits for memory. Below 500
// columns the factorization is fast enough not to bother.
int max_gram_trial_iterations(uword k) { return k < 500 ? 0 : k / 50; }

} // namespace

// With `center`, A is implicitly replaced by HA, where H = I - 11'/n removes
// column means. HA itself is never formed (it would densify a sparse A): each
// solver below gets a rank-one correction instead. Requires `rhs` to sum to
// zero, in which case the solution dy does too.
template <typename MatType>
List conjgrad_linsolver(const MatType &A, const arma::vec &rhs,
                        const arma::vec &u, double lam1, double lam2,
                        const GroupStruct &gs, int density, double sig,
                        List &par, bool center, GramCache &cache) {
  int n = rhs.n_elem;
  // 1: direct, 2: direct woodbury-formula, 3: pcg. Default matches the
  // MATLAB reference's Linsolver_CG.m exactly (it defaults to 3, not 1) --
  // without this, the largest/densest problems that neither of the two
  // `if`s below reassigns would otherwise silently fall through to the
  // most expensive dense path, backwards from intent.
  int solver = 3;
  int dn = 10000;

  if (n <= 1000) {
    solver = 1;
  }

  if (density <= n && density <= dn) {
    solver = 2;
  }

  // Ported verbatim from Linsolver_CG.m's third dispatch condition.
  if ((n > 5000 && density >= 1000) || (n > 2000 && density > 5000) ||
      (n > 100 && density > 8000)) {
    solver = 3;
  }

  arma::vec dy = rhs;
  arma::vec resnrm = {0.0};
  int solve_ok = 1;

  ActiveSet active = find_active_set(u, lam1, lam2, gs, sig);
  // With no active columns the Newton matrix is just the identity.
  if (active.num_cols() > 0) {
    // Solves the n x n system by matrix-free iterations.
    auto iterate_on_rows = [&](List &pcg_par) {
      auto AJ = columns(A, active.cols);
      MatVecFun Afun = [&](const arma::vec &r) -> arma::vec {
        arma::vec out = newton_times(AJ, active, r);
        if (center) {
          out -= mean(out);
        }
        return out;
      };
      List result = psqmrGL(Afun, rhs, pcg_par);
      dy = as<arma::vec>(result["x"]);
      resnrm = as<arma::vec>(result["resnrm"]);
      solve_ok = as<int>(result["solve_ok"]);
    };
    bool give_up = par.containsElementNamed("skip_trial") &&
                   as<bool>(par["skip_trial"]);

    if (solver == 1) {
      int trial =
          give_up ? 0 : max_trial_iterations_on_rows(columns(A, active.cols), n);
      bool solved = false;
      if (trial > 0) {
        List trial_par = clone(par);
        trial_par["maxit"] = trial;
        iterate_on_rows(trial_par);
        solved = solve_ok == 1;
        par["skip_trial"] = !solved;
      }
      if (solved) {
        par["matrix_free"] = true;
      } else {
        arma::mat V = outer(A, active);
        V.diag() += 1;
        if (center) {
          // V = I + AMA' becomes HVH + 11'/n = I + HAMA'H.
          rowvec col_means = mean(V, 0);
          double grand_mean = mean(col_means);
          V.each_row() -= col_means;
          V.each_col() -= col_means.t();
          V += grand_mean + 1.0 / n;
        }
        dy = solve_spd(V, rhs);
        resnrm = {0.0};
        solve_ok = 1;
      }
    } else if (solver == 3 && active.num_cols() > (uword)n) {
      par["matrix_free"] = true;
      iterate_on_rows(par);
    } else {
      auto AJ = columns(A, active.cols);
      arma::vec rhs_reduced = active.root_times(AJ.trans_times(rhs));
      arma::vec w;

      // Solves the reduced system I + D^T D iteratively, given a function that
      // multiplies by the Gram matrix of the (centered) active columns.
      auto iterate = [&](List &pcg_par, const MatVecFun &gram_times) {
        MatVecFun Afun = [&](const arma::vec &x) -> arma::vec {
          return x + active.root_times(gram_times(active.root_times(x)));
        };
        List result = psqmrGL(Afun, rhs_reduced, pcg_par);
        w = as<arma::vec>(result["x"]);
        resnrm = as<arma::vec>(result["resnrm"]);
        solve_ok = as<int>(result["solve_ok"]);
      };
      MatVecFun matrix_free = [&](const arma::vec &v) -> arma::vec {
        arma::vec Av = AJ.times(v);
        if (center) {
          Av -= mean(Av);
        }
        return AJ.trans_times(Av);
      };

      // Well-conditioned systems, which are common for a sparse A, take far
      // fewer iterations than a factorization is worth. If this one does
      // not, neither will the rest of the solve at this lambda.
      bool solved = false;
      int trial = give_up ? 0 : max_trial_iterations(AJ);
      if (solver == 3) {
        iterate(par, matrix_free);
        solved = true;
      } else if (trial > 0) {
        List trial_par = clone(par);
        trial_par["maxit"] = trial;
        iterate(trial_par, matrix_free);
        solved = solve_ok == 1;
        par["skip_trial"] = !solved;
      }
      if (solved) {
        par["matrix_free"] = true;
      }
      if (!solved) {
        add_to_cache(A, active.cols, cache);
        // (HA)'(HA) = A'A - n * a * a', with a the column means of A.
        arma::vec col_means;
        if (center) {
          col_means = AJ.trans_times(ones<vec>(n)) / n;
        }
        // Not after a failed first try, which would only fail again.
        trial = give_up || trial > 0 ? 0
                                     : max_gram_trial_iterations(cache.size());
        if (trial > 0) {
          List trial_par = clone(par);
          trial_par["maxit"] = trial;
          iterate(trial_par, [&](const arma::vec &v) -> arma::vec {
            arma::vec out = cache.times(active.cols, v);
            if (center) {
              out -= n * dot(col_means, v) * col_means;
            }
            return out;
          });
          solved = solve_ok == 1;
          par["skip_trial"] = !solved;
        }
        if (!solved) {
          arma::mat V2 = cache.gram(active.cols);
          if (center) {
            V2 -= n * col_means * col_means.t();
          }
          active.apply_root_both_sides(V2);
          V2.diag() += 1;
          w = solve_spd(V2, rhs_reduced);
          resnrm = {0.0};
          solve_ok = 1;
        }
      }
      dy = rhs - AJ.times(active.root_times(w));
    }
  }

  if (center) {
    dy -= mean(dy);
  }

  return List::create(Named("dy") = dy, Named("resnrm") = resnrm,
                      Named("solve_ok") = solve_ok);
}

// Explicit instantiations
template List conjgrad_linsolver<sp_mat>(const sp_mat &A, const vec &rhs,
                                         const vec &u, double lam1, double lam2,
                                         const GroupStruct &gs, int density,
                                         double sig, List &par, bool center,
                                         GramCache &cache);

template List conjgrad_linsolver<mat>(const mat &A, const vec &rhs,
                                      const vec &u, double lam1, double lam2,
                                      const GroupStruct &gs, int density,
                                      double sig, List &par, bool center,
                                         GramCache &cache);

// The two interfaces below exist solely to give testthat a seam onto this
// otherwise-internal C++ routine (no @export roxygen tag, so NAMESPACE
// never lists them -- reachable only via sglssnal:::, mirroring how
// sglssnal_main_interface/_dense are used elsewhere in this package).
// [[Rcpp::export]]
List conjgrad_linsolver_interface(const arma::sp_mat &A, const arma::vec &rhs,
                                  const arma::vec &u, double lam1,
                                  double lam2, const List &gs_list,
                                  int density, double sig, List par,
                                  bool center = false) {
  GroupStruct gs(gs_list);
  GramCache cache;
  return conjgrad_linsolver(A, rhs, u, lam1, lam2, gs, density, sig, par,
                            center, cache);
}

// [[Rcpp::export]]
List conjgrad_linsolver_interface_dense(const arma::mat &A,
                                        const arma::vec &rhs,
                                        const arma::vec &u, double lam1,
                                        double lam2, const List &gs_list,
                                        int density, double sig, List par,
                                        bool center = false) {
  GroupStruct gs(gs_list);
  GramCache cache;
  return conjgrad_linsolver(A, rhs, u, lam1, lam2, gs, density, sig, par,
                            center, cache);
}