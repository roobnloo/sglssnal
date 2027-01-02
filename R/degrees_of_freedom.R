#' Degrees of freedom of each lambda of a fit
#' @description The divergence of the fitted values with respect to `b`, which
#'   for a sparse-group lasso is (Vaiter et al. 2012, Theorem 2)
#'   `tr((Z'Z + P)^-1 Z'Z)`. Here `Z` holds the active columns of `A` as the
#'   solver sees them (standardized and centered) and `P` is the Hessian of the
#'   group penalty at the solution.
#' @param fit Object of class `sglssnal`.
#' @param A The design matrix that `fit` was computed from.
#' @noRd
degrees_of_freedom <- function(fit, A) {
  codes <- match(fit$group, sort(unique(fit$group)))
  vapply(seq_along(fit$lambda), function(i) {
    active <- which(fit$x[, i] != 0)
    if (length(active) == 0) {
      return(as.numeric(fit$intercept))
    }
    Z <- A[, active, drop = FALSE]
    if (!inherits(Z, "sparseMatrix")) {
      # Drops classes that Matrix products do not accept, such as "AsIs".
      Z <- matrix(as.numeric(Z), nrow(Z))
    }
    x <- fit$x[active, i]
    if (fit$standardize) {
      scale <- sqrt(nrow(Z)) * column_sd(Z)
      Z <- Z %*% Matrix::Diagonal(x = 1 / scale)
      x <- x * scale
    }
    lambda_unit <- if (fit$standardize) sqrt(nrow(Z)) else nrow(Z)
    weights <- (1 - fit$alpha) * fit$lambda[i] * lambda_unit * fit$pfgroup
    fit$intercept + df_active(
      reduce_rows(Z, fit$intercept), x, codes[active], weights
    )
  }, numeric(1))
}

#' `tr((Z'Z + P)^-1 Z'Z)` without forming `Z'Z`
#' @description Within a group with coefficients `x_g`, `P` is
#'   `weight / ||x_g|| * (I - u u')`, `u = x_g / ||x_g||`. So the direction `u` is
#'   not penalized and counts fully, and the rest is a ridge regression. This
#'   form also holds when `Z` has more columns than rows.
#' @param Z Dense matrix of active columns.
#' @param x Their coefficients, all nonzero.
#' @param codes Group number of each column.
#' @param weights Group penalty of each group, by group number.
#' @noRd
df_active <- function(Z, x, codes, weights) {
  weight <- weights[codes]
  free <- weight == 0
  unpenalized <- Z[, free, drop = FALSE]

  Z <- Z[, !free, drop = FALSE]
  if (ncol(Z) == 0) {
    return(qr(unpenalized)$rank)
  }
  x <- x[!free]
  g <- match(codes[!free], unique(codes[!free]))
  norms <- sqrt(rowsum(x^2, g))[g]
  u <- x / norms
  along <- t(rowsum(t(Z) * u, g))
  across <- Z - along[, g, drop = FALSE] * rep(u, each = nrow(Z))
  across <- across * rep(sqrt(norms / weight[!free]), each = nrow(Z))

  unpenalized <- qr(cbind(unpenalized, along))
  d <- svd(qr.resid(unpenalized, across), nu = 0, nv = 0)$d^2
  unpenalized$rank + sum(d / (1 + d))
}

#' Dense matrix with the same inner products as Z (centered if `center`) and at
#' most as many rows as columns
#' @noRd
reduce_rows <- function(Z, center) {
  n <- nrow(Z)
  means <- if (center) Matrix::colMeans(Z) else numeric(ncol(Z))
  if (n > ncol(Z) && inherits(Z, "sparseMatrix")) {
    # Keeps Z sparse, which centering and a QR factorization would not.
    gram <- as.matrix(Matrix::crossprod(Z)) - n * tcrossprod(means)
    e <- eigen(gram, symmetric = TRUE)
    return(sqrt(pmax(e$values, 0)) * t(e$vectors))
  }
  Z <- as.matrix(Z) - rep(means, each = n)
  if (n > ncol(Z)) {
    factors <- qr(Z, LAPACK = TRUE)
    Z <- qr.R(factors)[, order(factors$pivot), drop = FALSE]
  }
  Z
}
