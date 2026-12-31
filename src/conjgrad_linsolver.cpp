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
};

ActiveSet find_active_set(const arma::vec &u, double lam1, double lam2,
                          const GroupStruct &gs, double sig) {
  vec prox1u = proximal_l1(u, lam1);
  vec grp_norms(gs.num_group);
  projection_l2(gs.pma * prox1u, lam2, gs, grp_norms);

  ActiveSet active;
  active.grp_start.push_back(0);
  for (uword k = 0; k < gs.num_group; k++) {
    // projection_l2 zeroes the norm of every group inside the l2 ball.
    if (grp_norms(k) == 0) {
      continue;
    }
    // cw < grp_norms(k), so shrink < 1 and both square roots are safe.
    double shrink = lam2 * gs.ind(2, k) / grp_norms(k);
    double scale = std::sqrt(sig * (1 - shrink));
    double dir_scale = std::sqrt(std::sqrt(sig) - scale) / grp_norms(k);

    uword last = gs.ind(1, k);
    for (uword e = gs.ind(0, k); e <= last; e++) {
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

// The active columns A_J. For a dense A they are copied into one block, so
// that products with them are single BLAS calls. For a sparse A they are read
// in place.
class DenseColumns {
public:
  DenseColumns(const mat &A, const ActiveSet &active)
      : AJ(A.cols(uvec(active.cols))) {}

  vec times(const vec &w) const { return AJ * w; }
  vec trans_times(const vec &r) const { return AJ.t() * r; }
  mat gram() const { return AJ.t() * AJ; }

private:
  mat AJ;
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
  SparseColumns(const sp_mat &A, const ActiveSet &active)
      : A(A), cols(active.cols) {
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
      double total = 0;
      for (uword e = A.col_ptrs[cols[j]]; e < A.col_ptrs[cols[j] + 1]; e++) {
        total += A.values[e] * r[A.row_indices[e]];
      }
      out[j] = total;
    }
    return out;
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
  void add_column(uword j, double weight, double *out) const {
    for (uword e = A.col_ptrs[cols[j]]; e < A.col_ptrs[cols[j] + 1]; e++) {
      out[A.row_indices[e]] += weight * A.values[e];
    }
  }

  const sp_mat &A;
  const std::vector<uword> &cols;
};

mat outer(const sp_mat &A, const ActiveSet &active) {
  return SparseColumns(A, active).outer(active);
}

DenseColumns active_columns(const mat &A, const ActiveSet &active) {
  return DenseColumns(A, active);
}
SparseColumns active_columns(const sp_mat &A, const ActiveSet &active) {
  return SparseColumns(A, active);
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

} // namespace

// With `center`, A is implicitly replaced by HA, where H = I - 11'/n removes
// column means. HA itself is never formed (it would densify a sparse A): each
// solver below gets a rank-one correction instead. Requires `rhs` to sum to
// zero, in which case the solution dy does too.
template <typename MatType>
List conjgrad_linsolver(const MatType &A, const arma::vec &rhs,
                        const arma::vec &u, double lam1, double lam2,
                        const GroupStruct &gs, int density, double sig,
                        List &par, bool center) {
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
    if (solver == 1) {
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
      dy = solve(V, rhs, solve_opts::likely_sympd);
    } else {
      auto AJ = active_columns(A, active);
      arma::vec rhs_reduced = active.root_times(AJ.trans_times(rhs));
      arma::vec w;

      // Solves the reduced system I + D^T D by matrix-free iterations.
      auto iterate = [&](List &pcg_par) {
        MatVecFun Afun = [&](const arma::vec &x) -> arma::vec {
          arma::vec Dx = AJ.times(active.root_times(x));
          if (center) {
            Dx -= mean(Dx);
          }
          return x + active.root_times(AJ.trans_times(Dx));
        };
        List result = psqmrGL(Afun, rhs_reduced, pcg_par);
        w = as<arma::vec>(result["x"]);
        resnrm = as<arma::vec>(result["resnrm"]);
        solve_ok = as<int>(result["solve_ok"]);
      };

      if (solver == 3) {
        iterate(par);
      } else {
        // Well-conditioned systems, which are common for a sparse A, take far
        // fewer iterations than a factorization is worth. If this one does
        // not, neither will the rest of the solve at this lambda.
        bool solved = false;
        bool give_up = par.containsElementNamed("skip_trial") &&
                       as<bool>(par["skip_trial"]);
        int trial = give_up ? 0 : max_trial_iterations(AJ);
        if (trial > 0) {
          List trial_par = clone(par);
          trial_par["maxit"] = trial;
          iterate(trial_par);
          solved = solve_ok == 1;
          par["skip_trial"] = !solved;
        }
        if (!solved) {
          arma::mat V2 = AJ.gram();
          if (center) {
            // (HA)'(HA) = A'A - n * a * a', with a the column means of A.
            arma::vec col_means = AJ.trans_times(ones<vec>(n)) / n;
            V2 -= n * col_means * col_means.t();
          }
          // M^{1/2} V2 M^{1/2}, one side at a time.
          active.apply_root(V2);
          inplace_trans(V2);
          active.apply_root(V2);
          V2.diag() += 1;
          w = solve(V2, rhs_reduced, solve_opts::likely_sympd);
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
                                         double sig, List &par, bool center);

template List conjgrad_linsolver<mat>(const mat &A, const vec &rhs,
                                      const vec &u, double lam1, double lam2,
                                      const GroupStruct &gs, int density,
                                      double sig, List &par, bool center);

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
  uvec G = as<uvec>(gs_list["G"]);
  mat ind = as<mat>(gs_list["ind"]);
  uword num_group = ind.n_cols;
  GroupStruct gs = {as<sp_mat>(gs_list["pma"]), G, ind, num_group};
  return conjgrad_linsolver(A, rhs, u, lam1, lam2, gs, density, sig, par,
                            center);
}

// [[Rcpp::export]]
List conjgrad_linsolver_interface_dense(const arma::mat &A,
                                        const arma::vec &rhs,
                                        const arma::vec &u, double lam1,
                                        double lam2, const List &gs_list,
                                        int density, double sig, List par,
                                        bool center = false) {
  uvec G = as<uvec>(gs_list["G"]);
  mat ind = as<mat>(gs_list["ind"]);
  uword num_group = ind.n_cols;
  GroupStruct gs = {as<sp_mat>(gs_list["pma"]), G, ind, num_group};
  return conjgrad_linsolver(A, rhs, u, lam1, lam2, gs, density, sig, par,
                            center);
}