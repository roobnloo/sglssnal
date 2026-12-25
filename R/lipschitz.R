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
  if (!center && !inherits(A, "sparseMatrix")) {
    gram <- as.matrix(if (nrow(A) > ncol(A)) crossprod(A) else tcrossprod(A))
    # RSpectra needs at least a 3 x 3 matrix.
    if (nrow(gram) < 3) {
      return(max(eigen(gram, symmetric = TRUE, only.values = TRUE)$values))
    }
    return(largest_eigenvalue(gram, function(v) as.numeric(gram %*% v), nrow(gram)))
  }

  gram_times <- function(v) {
    if (center) {
      v <- v - mean(v)
    }
    u <- as.numeric(A %*% crossprod(A, v))
    if (center) u - mean(u) else u
  }
  largest_eigenvalue(function(v, args) gram_times(v), gram_times, nrow(A))
}

#' Largest eigenvalue of an n x n positive semidefinite matrix.
#' @description RSpectra can stop with "eigen decomposition failed" on a
#'   matrix of rank one, such as `tcrossprod(A)` for a single-column A. Any
#'   product with a rank-one matrix is already an eigenvector, so that case is
#'   detected and answered here.
#' @param M The matrix, or a function(v, args) returning its product with v.
#' @param times function(v) returning the product of the matrix with v.
#' @param n Number of rows of the matrix.
#' @noRd
largest_eigenvalue <- function(M, times, n) {
  # A fixed start vector with no structure in common with typical data, so that
  # the result is reproducible and the user's random seed is left alone.
  v <- times(sin(seq_len(n)))
  v_norm <- sqrt(sum(v^2))
  if (v_norm > 0) {
    v <- v / v_norm
    Mv <- times(v)
    value <- sum(v * Mv)
    if (sqrt(sum((Mv - value * v)^2)) <= 1e-12 * value) {
      return(value)
    }
  }
  RSpectra::eigs_sym(M, k = 1, n = n, opts = list(retvec = FALSE))$values
}
