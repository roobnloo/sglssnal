#ifndef USE_FC_LEN_T
#define USE_FC_LEN_T
#endif
#include <Rcpp.h>
#include <R_ext/Lapack.h>
#include <vector>
#ifndef FCONE
#define FCONE
#endif

// These two call LAPACK directly because arma::qr_econ() also forms Q, which
// costs as much as the factorization and as much memory as X. Only products
// with Q are needed here.

// Householder QR of X (m x k, m >= k). Returns R along with LAPACK's compact
// form of Q, for apply_q().
// [[Rcpp::export]]
Rcpp::List householder_qr(const Rcpp::NumericMatrix &X) {
  Rcpp::NumericMatrix qr = Rcpp::clone(X);
  int m = qr.nrow(), k = qr.ncol(), lwork = -1, info = 0;
  Rcpp::NumericVector tau(k);
  double size;
  F77_CALL(dgeqrf)
  (&m, &k, qr.begin(), &m, tau.begin(), &size, &lwork, &info);
  lwork = static_cast<int>(size);
  std::vector<double> work(lwork);
  F77_CALL(dgeqrf)
  (&m, &k, qr.begin(), &m, tau.begin(), work.data(), &lwork, &info);
  if (info != 0) {
    Rcpp::stop("QR factorization failed (LAPACK dgeqrf info = %d)", info);
  }

  Rcpp::NumericMatrix R(k, k);
  for (int j = 0; j < k; j++) {
    for (int i = 0; i <= j; i++) {
      R(i, j) = qr(i, j);
    }
  }
  return Rcpp::List::create(Rcpp::Named("qr") = qr, Rcpp::Named("tau") = tau,
                            Rcpp::Named("R") = R);
}

// Q * Y for the first k columns of Q, where Y is k x l.
// [[Rcpp::export]]
Rcpp::NumericMatrix apply_q(const Rcpp::List &fact,
                            const Rcpp::NumericMatrix &Y) {
  Rcpp::NumericMatrix qr = fact["qr"];
  Rcpp::NumericVector tau = fact["tau"];
  int m = qr.nrow(), k = qr.ncol(), l = Y.ncol(), lwork = -1, info = 0;
  Rcpp::NumericMatrix out(m, l);
  for (int j = 0; j < l; j++) {
    std::copy(Y.column(j).begin(), Y.column(j).end(), out.column(j).begin());
  }
  double size;
  F77_CALL(dormqr)
  ("L", "N", &m, &l, &k, qr.begin(), &m, tau.begin(), out.begin(), &m, &size,
   &lwork, &info FCONE FCONE);
  lwork = static_cast<int>(size);
  std::vector<double> work(lwork);
  F77_CALL(dormqr)
  ("L", "N", &m, &l, &k, qr.begin(), &m, tau.begin(), out.begin(), &m,
   work.data(), &lwork, &info FCONE FCONE);
  if (info != 0) {
    Rcpp::stop("applying Q failed (LAPACK dormqr info = %d)", info);
  }
  return out;
}
