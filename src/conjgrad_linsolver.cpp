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

// The active columns of A (those with a nonzero prox1u entry, in a group that
// survives the group-level shrinkage), stored group by group.
struct ActiveSet {
  std::vector<uword> cols;      // column ids into A
  std::vector<double> scale;    // weight of each active column in D
  std::vector<double> grp_coef; // weight of each active column in A_G * v_G
  std::vector<uword> grp_start; // offsets into cols; one past the end is last

  uword num_cols() const { return cols.size(); }
  uword num_groups() const { return grp_start.size() - 1; }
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
    // cw < grp_norms(k), so shrink < 1 and the square root is safe.
    double shrink = lam2 * gs.ind(2, k) / grp_norms(k);
    double scale = std::sqrt(sig * (1 - shrink));
    double grp_scale = std::sqrt(sig * shrink) / grp_norms(k);

    uword last = gs.ind(1, k);
    for (uword e = gs.ind(0, k); e <= last; e++) {
      uword col = gs.elem_ids(e);
      if (prox1u(col) != 0) {
        active.cols.push_back(col);
        active.scale.push_back(scale);
        active.grp_coef.push_back(grp_scale * prox1u(col));
      }
    }
    active.grp_start.push_back(active.cols.size());
  }
  return active;
}

void fill_woodbury_D(const mat &A, const ActiveSet &active, mat &D) {
  uword num_cols = active.num_cols();
  D.zeros(A.n_rows, num_cols + active.num_groups());

  for (uword k = 0; k < active.num_groups(); k++) {
    double *grp_col = D.colptr(num_cols + k);
    for (uword j = active.grp_start[k]; j < active.grp_start[k + 1]; j++) {
      const double *a = A.colptr(active.cols[j]);
      double *d = D.colptr(j);
      double scale = active.scale[j];
      double coef = active.grp_coef[j];
      for (uword i = 0; i < A.n_rows; i++) {
        d[i] = scale * a[i];
        grp_col[i] += coef * a[i];
      }
    }
  }
}

// Writes D's compressed columns in one pass. Assigning blocks of columns to an
// sp_mat instead would copy the whole matrix on every assignment.
void fill_woodbury_D(const sp_mat &A, const ActiveSet &active, sp_mat &D) {
  uword num_cols = active.num_cols();
  uword num_groups = active.num_groups();
  A.sync();

  uword nnz = 0;
  for (uword col : active.cols) {
    nnz += A.col_ptrs[col + 1] - A.col_ptrs[col];
  }

  // A group's column has at most as many nonzeros as its members combined.
  std::vector<uword> row_ids, col_ptrs;
  std::vector<double> values;
  row_ids.reserve(2 * nnz);
  values.reserve(2 * nnz);
  col_ptrs.reserve(num_cols + num_groups + 1);
  col_ptrs.push_back(0);

  for (uword j = 0; j < num_cols; j++) {
    uword col = active.cols[j];
    for (uword e = A.col_ptrs[col]; e < A.col_ptrs[col + 1]; e++) {
      row_ids.push_back(A.row_indices[e]);
      values.push_back(active.scale[j] * A.values[e]);
    }
    col_ptrs.push_back(row_ids.size());
  }

  std::vector<double> grp_col(A.n_rows, 0.0);
  std::vector<char> seen(A.n_rows, 0);
  std::vector<uword> grp_rows;
  for (uword k = 0; k < num_groups; k++) {
    grp_rows.clear();
    for (uword j = active.grp_start[k]; j < active.grp_start[k + 1]; j++) {
      uword col = active.cols[j];
      for (uword e = A.col_ptrs[col]; e < A.col_ptrs[col + 1]; e++) {
        uword row = A.row_indices[e];
        if (!seen[row]) {
          seen[row] = 1;
          grp_rows.push_back(row);
        }
        grp_col[row] += active.grp_coef[j] * A.values[e];
      }
    }
    std::sort(grp_rows.begin(), grp_rows.end());
    for (uword row : grp_rows) {
      row_ids.push_back(row);
      values.push_back(grp_col[row]);
      grp_col[row] = 0;
      seen[row] = 0;
    }
    col_ptrs.push_back(row_ids.size());
  }

  D = sp_mat(uvec(row_ids), uvec(col_ptrs), vec(values), A.n_rows,
             num_cols + num_groups);
}

// Builds the factor D (n x sp_dim) that all three solvers share. The Newton
// matrix is I + D D^T (solver 1), and by the Woodbury formula it can be solved
// through the reduced system I + D^T D, either directly (solver 2) or
// iteratively via matrix-free matvecs (solver 3). Returns false (matching
// MATLAB's inverted-"id_yes" convention) when there's no active correction
// to apply, i.e. the Newton system is just the identity.
//
// D is made of scaled columns of A plus one column A_G * v_G per active
// group, so it is as dense as A is. It is therefore stored as MatType: a
// dense D held in an sp_mat makes every product with it needlessly slow, and
// a sparse D held in a mat gives up A's sparsity.
template <typename MatType>
bool build_woodbury_D(const arma::vec &u, const MatType &A, double lam1,
                      double lam2, const GroupStruct &gs, double sig,
                      MatType &D) {
  ActiveSet active = find_active_set(u, lam1, lam2, gs, sig);
  if (active.num_cols() == 0) {
    return false;
  }
  fill_woodbury_D(A, active, D);
  return true;
}

// X^T X as a dense matrix. It is generically dense even for a sparse X, so the
// sparse version accumulates straight into dense storage.
mat gram(const mat &X) { return X.t() * X; }

mat gram(const sp_mat &X) {
  sp_mat Xt = X.t();
  X.sync();
  Xt.sync();
  mat G = zeros(X.n_cols, X.n_cols);
  for (uword j = 0; j < X.n_cols; j++) {
    double *g = G.colptr(j);
    for (uword e = X.col_ptrs[j]; e < X.col_ptrs[j + 1]; e++) {
      uword row = X.row_indices[e];
      double x = X.values[e];
      // Row indices are sorted, so this visits the upper triangle only.
      for (uword f = Xt.col_ptrs[row]; f < Xt.col_ptrs[row + 1]; f++) {
        uword i = Xt.row_indices[f];
        if (i > j) {
          break;
        }
        g[i] += x * Xt.values[f];
      }
    }
  }
  return symmatu(G);
}

// X X^T as a dense matrix.
mat outer_gram(const mat &X) { return X * X.t(); }
mat outer_gram(const sp_mat &X) { return gram(sp_mat(X.t())); }

template <typename MatType>
void mat_ssn(const arma::vec &u, const MatType &A, double lam1, double lam2,
             const GroupStruct &gs, double sig, arma::mat &V) {
  MatType D;
  if (!build_woodbury_D(u, A, lam1, lam2, gs, sig, D)) {
    V = eye(A.n_rows, A.n_rows);
    return;
  }
  V = outer_gram(D);
  V.diag() += 1;
}

template <typename MatType>
bool mat2_ssn(const arma::vec &u, const MatType &A, double lam1, double lam2,
              const GroupStruct &gs, double sig, arma::mat &V2, MatType &D) {
  if (!build_woodbury_D(u, A, lam1, lam2, gs, sig, D)) {
    return false;
  }
  V2 = gram(D);
  V2.diag() += 1;
  return true;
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

  arma::vec dy;
  arma::vec resnrm = {0.0};
  int solve_ok = 0;

  if (solver == 1) {
    arma::mat V;
    mat_ssn(u, A, lam1, lam2, gs, sig, V);
    if (center) {
      // V = I + AMA' becomes HVH + 11'/n = I + HAMA'H.
      rowvec col_means = mean(V, 0);
      double grand_mean = mean(col_means);
      V.each_row() -= col_means;
      V.each_col() -= col_means.t();
      V += grand_mean + 1.0 / n;
    }
    dy = solve(V, rhs, solve_opts::likely_sympd);
    solve_ok = 1;
  }

  if (solver == 2) {
    arma::mat V2;
    MatType D;
    if (mat2_ssn(u, A, lam1, lam2, gs, sig, V2, D)) {
      arma::vec rhstmp = D.t() * rhs;
      if (center) {
        // (HD)'(HD) = D'D - n * d * d', with d the column means of D.
        arma::vec d_mean = D.t() * ones<vec>(n) / n;
        V2 -= n * d_mean * d_mean.t();
      }
      dy = solve(V2, rhstmp, solve_opts::likely_sympd);
      dy = D * dy;
      dy = rhs - dy;
    } else {
      dy = rhs;
    }
    solve_ok = 1;
  }

  if (solver == 3) {
    MatType D;
    if (!build_woodbury_D(u, A, lam1, lam2, gs, sig, D)) {
      dy = rhs;
      solve_ok = 1;
    } else {
      arma::vec rhstmp = D.t() * rhs;
      // Never materializes anything larger than the D built above -- the
      // whole point of this path. Reduced system is D^T D + I, applied
      // matrix-free.
      MatVecFun Afun = [&D, center](const arma::vec &x) -> arma::vec {
        arma::vec Dx = D * x;
        if (center) {
          Dx -= mean(Dx);
        }
        return x + D.t() * Dx;
      };
      List psqmr_result = psqmrGL(Afun, rhstmp, par);
      arma::vec dy_reduced = as<arma::vec>(psqmr_result["x"]);
      resnrm = as<arma::vec>(psqmr_result["resnrm"]);
      solve_ok = as<int>(psqmr_result["solve_ok"]);
      dy = rhs - D * dy_reduced;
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