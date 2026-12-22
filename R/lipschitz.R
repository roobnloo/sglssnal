#' Largest eigenvalue of A A^T, used as the Lipschitz constant of the
#' least-squares gradient.
#' @description `which = "LA"` and `which = "LM"` are equivalent here
#'   -- `tcrossprod(A)` is always positive semidefinite, so its largest
#'   eigenvalue by magnitude and its largest eigenvalue algebraically are
#'   the same value by construction -- and `"LA"` is not a valid `which`
#'   for `RSpectra::eigs()`'s plain-`matrix` (dense) method, so `"LM"`
#'   (the default) is the only choice that works for both.
#' @param A n x p design matrix (dense or sparse).
#' @param center Whether to use the column-centered A. The centering is
#'   applied matrix-free, since forming it would densify a sparse A.
#' @noRd
compute_lip <- function(A, center = FALSE) {
  eigsopt <- list(retvec = FALSE)
  if (!center) {
    return(RSpectra::eigs(tcrossprod(A), k = 1, opts = eigsopt)$values)
  }

  centered_gram <- function(v, args) {
    u <- as.numeric(A %*% crossprod(A, v - mean(v)))
    u - mean(u)
  }
  RSpectra::eigs_sym(centered_gram, k = 1, n = nrow(A), opts = eigsopt)$values
}
