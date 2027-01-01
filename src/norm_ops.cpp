#include "norm_ops.h"

using namespace arma;

arma::vec proximal_l1(const arma::vec &w, double lam) {
  if (lam < 0) {
    Rcpp::stop("lam must be non-negative");
  }
  return clamp(w - lam, 0.0, datum::inf) - clamp(-w - lam, 0.0, datum::inf);
}

arma::vec proximal_combo(const arma::vec &v, double lam1, double lam2,
                         const GroupStruct &gs) {
  if (lam2 < 0) {
    Rcpp::stop("lam must be non-negative");
  }
  vec u = proximal_l1(v, lam1);
  for (uword k = 0; k < gs.num_group; k++) {
    double l2norm = gs.norm_of(u, k);
    if (l2norm == 0) {
      continue;
    }
    double radius = lam2 * gs.weight(k);
    double keep = l2norm > radius ? 1 - radius / l2norm : 0;
    for (uword e = gs.start(k); e < gs.end(k); e++) {
      u[gs.elem_ids[e]] *= keep;
    }
  }
  return u;
}

// proximal_combo() for the screening in R/screening.R.
// [[Rcpp::export]]
Rcpp::NumericVector prox(const arma::vec &v, double lam1, double lam2,
                         const Rcpp::List &gs_list) {
  arma::vec u = proximal_combo(v, lam1, lam2, GroupStruct(gs_list));
  return Rcpp::NumericVector(u.begin(), u.end());
}

double group_l2_norm(const arma::vec &x, const GroupStruct &gs) {
  double sum_norms = 0;
  for (uword k = 0; k < gs.num_group; k++) {
    sum_norms += gs.weight(k) * gs.norm_of(x, k);
  }
  return sum_norms;
}

// Computes the number of non-zero elements of x up to a tolerance of r.
int cardcal(const arma::vec &x, double r) {
  double normx1 = sum(abs(x));

  vec absx_sorted = sort(abs(x), "descend");
  vec cumsum_absx = cumsum(absx_sorted);
  uword k = as_scalar(arma::find(cumsum_absx >= r * normx1, 1));
  return k + 1;
}