#' Extract estimated coefficients from a `sglssnal` object
#' @param object Fitted object of class `sglssnal`.
#' @param s Which lambdas to use:
#'   * `NULL` (default): every lambda the fit was computed at.
#'   * `"lambda.min"` or `"lambda.1se"`, for a fit from [cv.sglssnal()]: the
#'     lambda with the smallest cross-validation error, or the largest lambda
#'     whose error is within one standard error of it.
#'   * A numeric vector of lambda values. See the section on interpolation.
#' @param ... Additional arguments passed to or from other methods.
#' @return A matrix with an intercept row followed by one row per coefficient,
#'   and one column per lambda.
#' @section Interpolation:
#'   At a lambda on the fitted path, a numeric `s` gives the fitted solution.
#'   Between two of them it gives their linear interpolation, as in `glmnet` and
#'   `sparsegl`. That is an approximation: it is not the solution at `s`, and it
#'   has a nonzero wherever either neighbor does. For the solution itself, refit
#'   with `s` included in `lambda`.
#'
#'   Outside the path, `s` gives the nearest end, with a warning. There is no
#'   warning above a path that starts with an all-zero solution, since that is
#'   then also the solution at `s`.
#' @examples
#' set.seed(1)
#' n <- 50
#' p <- 20
#' A <- matrix(rnorm(n * p), n, p)
#' b <- rnorm(n)
#' group <- rep(1:4, each = 5)
#'
#' fit <- sglssnal(A, b, group, lambda = 0.5, alpha = 0.5)
#' coef(fit)
#'
#' path <- sglssnal(A, b, group, nlambda = 10, alpha = 0.5)
#' coef(path, s = c(1, 0.5))
#' @method coef sglssnal
#' @export
coef.sglssnal <- function(object, s = NULL, ...) {
  solution <- solution_at(object, s)
  x0 <- matrix(solution$x0, nrow = 1)
  rownames(x0) <- "(Intercept)"
  x <- rbind2(x0, solution$x)
  return(x)
}

#' Predict method for `sglssnal` objects
#' @inheritParams coef.sglssnal
#' @param newdata A matrix of new data.
#' @return A numeric matrix of predictions, with columns corresponding to lambda values.
#' @inheritSection coef.sglssnal Interpolation
#' @examples
#' set.seed(1)
#' n <- 50
#' p <- 20
#' A <- matrix(rnorm(n * p), n, p)
#' b <- rnorm(n)
#' group <- rep(1:4, each = 5)
#'
#' fit <- sglssnal(A, b, group, lambda = 0.5, alpha = 0.5)
#' predict(fit, A)
#'
#' cvfit <- cv.sglssnal(A, b, group, nlambda = 10, alpha = 0.5, nfolds = 3)
#' predict(cvfit, A[1:3, ], s = "lambda.min")
#' @method predict sglssnal
#' @export
predict.sglssnal <- function(object, newdata, s = NULL, ...) {
  solution <- solution_at(object, s)
  result <- times_solution(newdata, solution$x)
  if (object$intercept) {
    # One intercept per lambda, i.e. per column of result
    result <- result + rep(solution$x0, each = nrow(result))
  }
  return(result)
}

#' Print or summarize a `sglssnal` fit
#' @description `print()` shows one row per lambda: the number of nonzero
#'   coefficients and of groups containing one, the iterations used, and whether
#'   the solver converged. For a cross-validated fit it shows the lambdas
#'   selected by `s = "lambda.min"` and `s = "lambda.1se"` in [coef.sglssnal()]
#'   instead. `summary()` adds the objective value, relative duality gap, mean
#'   squared error and time for each lambda and, for a cross-validated fit, the
#'   cross-validation error and its standard error.
#'
#'   Given `A`, `summary()` also estimates the degrees of freedom `df` of each fit
#'   (Vaiter et al. 2012): how strongly the fitted values respond to `b`, plus one
#'   for an intercept. It is usually less than the number of nonzero coefficients,
#'   because the group penalty shrinks them. Computing it takes a factorization of
#'   the active columns of `A` for each lambda.
#'
#'   From `df` it computes `aic`, \eqn{n \log(\mathrm{mse}) + 2\,\mathrm{df}}, and
#'   `bic`, \eqn{n \log(\mathrm{mse}) + \log(n)\,\mathrm{df}}, on the scale of
#'   [stats::extractAIC()]. Smaller is better. They assume Gaussian errors of
#'   unknown variance and mean little where `df` is close to `n`: the fit then
#'   nearly interpolates `b`, and both can fall without limit.
#' @param x,object Fitted object of class `sglssnal` or `cv.sglssnal`, or for
#'   `print()` also the result of `summary()`.
#' @param A The design matrix that `object` was fitted to, to add `df`, `aic`
#'   and `bic`. Fits do not store it.
#' @param digits Number of significant digits to print.
#' @param ... Additional arguments passed to [print.data.frame()] by `print()`,
#'   and ignored by `summary()`.
#' @return `print()` returns `x` invisibly. `summary()` returns a list of class
#'   `summary.sglssnal` whose `path` component is a data frame with one row per
#'   lambda.
#' @references Vaiter, S., Deledalle, C., Peyré, G., Fadili, J., & Dossal, C.
#'   (2012). \emph{The degrees of freedom of the group lasso for a general
#'   design.} \url{https://arxiv.org/abs/1212.6478}.
#' @examples
#' set.seed(1)
#' n <- 50
#' p <- 20
#' A <- matrix(rnorm(n * p), n, p)
#' b <- as.numeric(A[, 1:5] %*% rnorm(5) + rnorm(n, sd = 0.1))
#' group <- rep(1:4, each = 5)
#'
#' fit <- sglssnal(A, b, group, nlambda = 5, alpha = 0.5)
#' fit
#' summary(fit)
#' summary(fit, A = A)
#'
#' cv.sglssnal(A, b, group, nlambda = 5, alpha = 0.5, nfolds = 3)
#' @export
print.sglssnal <- function(x, digits = max(3, getOption("digits") - 3), ...) {
  print_call(x$call)
  path <- summary(x)$path
  print(
    path[c("lambda", "nonzero", "groups", "iter", "converged")],
    digits = digits, ...
  )
  invisible(x)
}

#' @rdname print.sglssnal
#' @export
print.cv.sglssnal <- function(x, digits = max(3, getOption("digits") - 3), ...) {
  print_call(x$call)
  s <- summary(x)
  cat(sprintf(
    "%d-fold cross-validation over %d lambda value%s. Selected:\n\n",
    s$nfolds, nrow(s$path), if (nrow(s$path) != 1) "s" else ""
  ))
  columns <- c("lambda", "cv_error", "cv_se", "nonzero", "groups", "converged")
  selected <- s$path[s$selected, intersect(columns, names(s$path))]
  rownames(selected) <- names(s$selected)
  print(selected, digits = digits, ...)
  invisible(x)
}

#' @rdname print.sglssnal
#' @export
summary.sglssnal <- function(object, A = NULL, ...) {
  if (!is.null(A)) {
    stopifnot(
      "A must have the dimensions of the matrix the fit was computed from" =
        identical(dim(A), c(nrow(object$y), nrow(object$x)))
    )
  }
  nlambda <- length(object$lambda)
  info <- function(name) vapply(object$info, function(i) as.numeric(i[[name]]), 0)

  nonzero <- Matrix::which(object$x != 0, arr.ind = TRUE)
  groups <- unique(data.frame(
    group = as.character(object$group)[nonzero[, 1]], lambda = nonzero[, 2]
  ))

  path <- data.frame(
    lambda = object$lambda,
    nonzero = as.integer(info("nnz")),
    groups = tabulate(groups$lambda, nlambda),
    objective = object$obj[1, ],
    relgap = info("relgap"),
    mse = info("mse"),
    iter = as.integer(info("iter")),
    seconds = info("time_seconds"),
    converged = converged(object),
    row.names = colnames(object$x)
  )
  if (!is.null(A)) {
    df <- degrees_of_freedom(object, A)
    n <- nrow(A)
    path <- cbind(
      path[1:3],
      df = df, aic = n * log(path$mse) + 2 * df, bic = n * log(path$mse) + log(n) * df,
      path[-(1:3)]
    )
  }
  if (!is.null(object$cv_info)) {
    path$cv_error <- object$cv_info$cvm
    path$cv_se <- object$cv_info$cvsd
  }

  structure(
    list(
      call = object$call,
      n = nrow(object$y),
      p = nrow(object$x),
      ngroups = length(unique(object$group)),
      alpha = object$alpha,
      intercept = object$intercept,
      path = path,
      nfolds = object$cv_info$nfolds,
      selected = c(
        lambda.min = object$cv_info$cv_lambda_id,
        lambda.1se = object$cv_info$cv_lambda_1se_id
      )
    ),
    class = "summary.sglssnal"
  )
}

#' @rdname print.sglssnal
#' @export
print.summary.sglssnal <- function(x, digits = max(3, getOption("digits") - 3), ...) {
  print_call(x$call)
  cat(sprintf(
    "%d observations, %d coefficients in %d group%s, alpha = %g, %s intercept\n\n",
    x$n, x$p, x$ngroups, if (x$ngroups != 1) "s" else "", x$alpha,
    if (x$intercept) "with" else "no"
  ))
  print(x$path, digits = digits, ...)
  cat(sprintf(
    "\nConverged at %d of %d lambda value%s\n",
    sum(x$path$converged), nrow(x$path), if (nrow(x$path) != 1) "s" else ""
  ))
  if (!is.null(x$selected)) {
    cat(sprintf(
      "Selected by %d-fold cross-validation: %s\n", x$nfolds,
      paste0(
        names(x$selected), " = ",
        vapply(x$path$lambda[x$selected], format, "", digits = digits),
        " (", rownames(x$path)[x$selected], ")",
        collapse = ", "
      )
    ))
  }
  invisible(x)
}

# A call made through do.call() holds the data itself, so only the start of a
# long one is printed.
print_call <- function(call) {
  lines <- deparse(call, nlines = 6)
  if (length(lines) > 5) {
    lines <- c(lines[1:5], "  ...")
  }
  cat("Call:\n", paste0("  ", lines, "\n"), "\n", sep = "")
}
