#' Extract estimated coefficients from a `sglssnal` object
#' @param object Fitted object of class `sglssnal`.
#' @param ... Additional arguments passed to or from other methods.
#' @return A numeric matrix of estimated coefficients.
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
#' @method coef sglssnal
#' @export
coef.sglssnal <- function(object, ...) {
  x0 <- matrix(object$x0, nrow = 1)
  rownames(x0) <- "(Intercept)"
  x <- rbind2(x0, object$x)
  return(x)
}

#' Predict method for `sglssnal` objects
#' @param object Fitted object of class `sglssnal`.
#' @param newdata A matrix of new data.
#' @param ... Additional arguments passed to or from other methods.
#' @return A numeric matrix of predictions, with columns corresponding to lambda values.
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
#' @method predict sglssnal
#' @export
predict.sglssnal <- function(object, newdata, ...) {
  result <- newdata %*% object$x
  if (object$intercept) {
    # One intercept per lambda, i.e. per column of result
    result <- result + rep(object$x0, each = nrow(result))
  }
  return(result)
}

#' Print or summarize a `sglssnal` fit
#' @description `print()` shows one row per lambda: the number of nonzero
#'   coefficients and of groups containing one, the iterations used, and whether
#'   the solver converged. For a cross-validated fit it shows the selected lambda
#'   instead. `summary()` adds the objective value, relative duality gap, mean
#'   squared error and time for each lambda and, for a cross-validated fit, the
#'   cross-validation error.
#' @param x,object Fitted object of class `sglssnal` or `cv.sglssnal`, or for
#'   `print()` also the result of `summary()`.
#' @param digits Number of significant digits to print.
#' @param ... Additional arguments passed to [print.data.frame()] by `print()`,
#'   and ignored by `summary()`.
#' @return `print()` returns `x` invisibly. `summary()` returns a list of class
#'   `summary.sglssnal` whose `path` component is a data frame with one row per
#'   lambda.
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
  print(
    s$path[s$selected, c("lambda", "cv_error", "nonzero", "groups", "converged")],
    digits = digits, ...
  )
  invisible(x)
}

#' @rdname print.sglssnal
#' @export
summary.sglssnal <- function(object, ...) {
  nlambda <- length(object$lambda)
  info <- function(name) vapply(object$info, function(i) as.numeric(i[[name]]), 0)

  # Counted from the coefficients: info$nnz is the number of coefficients that
  # make up 99.9% of the l1 norm, not the number of nonzeros.
  nonzero <- Matrix::which(object$x != 0, arr.ind = TRUE)
  groups <- unique(data.frame(
    group = as.character(object$group)[nonzero[, 1]], lambda = nonzero[, 2]
  ))

  path <- data.frame(
    lambda = object$lambda,
    nonzero = tabulate(nonzero[, 2], nlambda),
    groups = tabulate(groups$lambda, nlambda),
    objective = object$obj[1, ],
    relgap = info("relgap"),
    mse = info("mse"),
    iter = as.integer(info("iter")),
    seconds = info("time_seconds"),
    converged = converged(object),
    row.names = colnames(object$x)
  )
  if (!is.null(object$cv_info)) {
    path$cv_error <- object$cv_info$cvm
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
      selected = object$cv_info$cv_lambda_id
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
      "Selected by %d-fold cross-validation: %s (lambda = %s)\n",
      x$nfolds, rownames(x$path)[x$selected],
      format(x$path$lambda[x$selected], digits = digits)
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
