#' Replace a tall dense least-squares problem by an equal one with few rows
#' @description With the QR factorization `cbind(A, b, y) = Q R`, multiplying
#'   by `t(Q)` leaves every inner product and norm of the columns unchanged.
#'   The solver only ever sees `A` and `b` through those, so it takes the same
#'   steps on the `ncol(R)` rows of `R` as on the original data, and stops at
#'   the same point. Only the dual variable `y` has to be mapped back.
#' @param A n x p dense design matrix, already standardized and centered.
#' @param b Response, already centered.
#' @param y Starting point for the dual variable.
#' @return A list with the smaller `A`, `b` and `y`, and `expand`, a function
#'   that maps a matrix of dual variables back to length n.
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
    expand = function(Y) apply_q(fact, Y)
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
