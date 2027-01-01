#' Replace a tall dense least-squares problem by an equal one with few rows
#' @description With the QR factorization `cbind(A, b, y) = Q R`, multiplying
#'   by `t(Q)` leaves every inner product and norm of the columns unchanged.
#'   The solver only ever sees `A` and `b` through those, so it takes the same
#'   steps on the `ncol(R)` rows of `R` as on the original data, and stops at
#'   the same point. Only the dual variable `y` has to be mapped back.
#' @param A n x p dense design matrix, already standardized and centered.
#' @param b Response, already centered.
#' @param y Starting point for the dual variable.
#' @return A list with the smaller `A`, `b` and `y`, the column means `A_mean`
#'   that were removed here (none, as `A` is already centered), and `expand`, a
#'   function that maps a matrix of dual variables back to length n. Its second
#'   argument, the primal variables they belong to, is not needed here.
#' @noRd
compress_rows <- function(A, b, y) {
  p <- ncol(A)
  start <- if (any(y != 0)) y
  fact <- householder_qr(cbind(A, b, start, deparse.level = 0))
  R <- fact$R
  fact$R <- NULL
  list(
    A = R[, seq_len(p), drop = FALSE],
    b = R[, p + 1],
    y = if (is.null(start)) numeric(nrow(R)) else R[, p + 2],
    A_mean = numeric(p),
    expand = function(Y, X) apply_q(fact, Y)
  )
}

#' Whether compress_rows() pays for itself
#' @description The factorization costs about as much as `p` products with `A`,
#'   less its speed advantage as a blocked operation, while a fit makes a few
#'   dozen products per lambda. So a wide `A` needs a long path.
#' @noRd
should_compress <- function(n, p, nlambda) {
  n >= 2 * (p + 2) && p <= 100 * nlambda
}

#' Replace a tall sparse least-squares problem by an equal one with few rows
#' @description The sparse counterpart of compress_rows(). Householder QR would
#'   fill in all of `A`, so `R` comes from a pivoted Cholesky factorization of
#'   the Gram matrix of `cbind(A, b, y)` instead, which a sparse `A` makes cheap.
#'   That squares the condition number, but the solver works with that Gram
#'   matrix anyway: it sees `A` and `b` only through inner products, and those
#'   are as accurate here as when it computes them itself.
#' @param A n x p sparse design matrix, already standardized.
#' @param b Response, already centered if `center`.
#' @param y Starting point for the dual variable, likewise.
#' @param center Whether to center the columns of `A`.
#' @return As for compress_rows(), except that `expand` uses both arguments.
#' @noRd
compress_rows_sparse <- function(A, b, y, center) {
  n <- nrow(A)
  p <- ncol(A)
  A <- methods::as(methods::as(A, "generalMatrix"), "CsparseMatrix")
  dimnames(A) <- NULL

  full_mean <- numeric(p)
  if (center) {
    # Subtracting means from the Gram matrix loses accuracy when a mean is far
    # above the spread of its column. Only a column without zeros can be like
    # that, and centering such a column directly costs no extra storage.
    full <- which(diff(A@p) == n)
    for (j in full) {
      entries <- A@p[j] + seq_len(n)
      full_mean[j] <- mean(A@x[entries])
      A@x[entries] <- A@x[entries] - full_mean[j]
    }
  }

  has_start <- any(y != 0)
  rest <- cbind(b, if (has_start) y, deparse.level = 0)
  k <- p + ncol(rest)
  A_rest <- as.matrix(crossprod(A, rest))
  gram <- rbind(
    cbind(as.matrix(crossprod(A)), A_rest),
    cbind(t(A_rest), crossprod(rest))
  )
  A_mean <- if (center) Matrix::colMeans(A) else numeric(p)
  means <- c(A_mean, numeric(k - p))
  gram <- gram - n * tcrossprod(means)

  # Scaled to a unit diagonal, so that the rank does not depend on the units of
  # the columns.
  scale <- sqrt(pmax(diag(gram), 0))
  scale[scale == 0] <- 1
  # chol() warns when the rank is deficient, which is handled below.
  R <- suppressWarnings(chol(gram / tcrossprod(scale), pivot = TRUE))
  rank <- attr(R, "rank")
  pivot <- attr(R, "pivot")
  R <- R[seq_len(rank), , drop = FALSE]
  basis <- pivot[seq_len(rank)]
  R_basis <- R[, seq_len(rank), drop = FALSE]
  R[, pivot] <- R
  R <- R * rep(scale, each = rank)

  small_A <- R[, seq_len(p), drop = FALSE]
  small_b <- R[, p + 1]
  list(
    A = small_A,
    b = small_b,
    y = if (has_start) R[, p + 2] else numeric(rank),
    A_mean = full_mean + A_mean,
    expand = function(Y, X) {
      # Q is cbind(A, b, y)[, basis] times the inverse of R_basis, which is
      # inaccurate when A is ill-conditioned. So split Y = (A X - b) - residual:
      # the first part needs no Q, and the second is tiny once converged.
      residual <- small_A %*% X - small_b - Y
      weights <- matrix(0, k, ncol(Y))
      weights[basis, ] <- backsolve(R_basis, residual)
      weights <- weights / scale
      X <- unname(X) - weights[seq_len(p), , drop = FALSE]
      out <- as.matrix(A %*% X) - b -
        rest %*% weights[-seq_len(p), , drop = FALSE]
      unname(out) - rep(colSums(A_mean * X), each = n)
    }
  )
}

#' Whether compress_rows_sparse() pays for itself
#' @description The new `A` is dense, so a product with it costs about `p^2`
#'   instead of `nnz`, the number of stored entries. This also keeps it from
#'   taking more memory than `A` does. Forming the Gram matrix costs about as
#'   much as `nnz / n` products with `A`, the average number of entries in a
#'   row, while a fit makes a few dozen per lambda.
#' @noRd
should_compress_sparse <- function(n, p, nnz, nlambda) {
  n >= 2 * (p + 2) && nnz >= as.numeric(p)^2 && nnz / n <= 50 * nlambda
}
