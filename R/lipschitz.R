#' Largest eigenvalue of A A^T, used as the Lipschitz constant of the
#' least-squares gradient.
#' @description For a dense A, this is the largest eigenvalue of whichever of
#'   `tcrossprod(A)` and `crossprod(A)` is smaller, since the two share their
#'   nonzero eigenvalues. For a sparse A, or with `center`, neither matrix is
#'   formed: products with A are applied one vector at a time.
#' @param A n x p design matrix (dense or sparse).
#' @param center Whether to use the column-centered A. The centering is
#'   applied matrix-free, since forming it would densify a sparse A.
#' @noRd
compute_lip <- function(A, center = FALSE) {
  eigsopt <- list(retvec = FALSE)

  if (!center && !inherits(A, "sparseMatrix")) {
    gram <- as.matrix(if (nrow(A) > ncol(A)) crossprod(A) else tcrossprod(A))
    # RSpectra needs at least a 3 x 3 matrix.
    if (nrow(gram) < 3) {
      return(max(eigen(gram, symmetric = TRUE, only.values = TRUE)$values))
    }
    return(RSpectra::eigs_sym(gram, k = 1, opts = eigsopt)$values)
  }

  gram_times <- function(v, args) {
    if (center) {
      v <- v - mean(v)
    }
    u <- as.numeric(A %*% crossprod(A, v))
    if (center) u - mean(u) else u
  }
  RSpectra::eigs_sym(gram_times, k = 1, n = nrow(A), opts = eigsopt)$values
}
