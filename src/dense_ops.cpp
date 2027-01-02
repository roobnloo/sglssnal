#include <RcppArmadillo.h>

// (A - shift) / scale, column by column. sweep() makes several copies of A.
// [[Rcpp::export]]
Rcpp::NumericMatrix shift_scale_columns(const Rcpp::NumericMatrix &A,
                                        const Rcpp::NumericVector &shift,
                                        const Rcpp::NumericVector &scale) {
  int n = A.nrow();
  Rcpp::NumericMatrix out(Rcpp::no_init(n, A.ncol()));
  for (int j = 0; j < A.ncol(); j++) {
    const double *from = &A[static_cast<R_xlen_t>(j) * n];
    double *to = &out[static_cast<R_xlen_t>(j) * n];
    for (int i = 0; i < n; i++) {
      to[i] = (from[i] - shift[j]) / scale[j];
    }
  }
  if (A.hasAttribute("dimnames")) {
    out.attr("dimnames") = A.attr("dimnames");
  }
  return out;
}

// A^T y. crossprod() first searches A for missing values, which takes longer.
// [[Rcpp::export]]
Rcpp::NumericVector trans_times(const arma::mat &A, const arma::vec &y) {
  arma::vec out = A.t() * y;
  return Rcpp::NumericVector(out.begin(), out.end());
}
