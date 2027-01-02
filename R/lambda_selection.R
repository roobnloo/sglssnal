# Helpers behind the `s` argument of coef() and predict().

#' Coefficients and intercepts of a fit at chosen lambdas
#' @param object Fitted object of class `sglssnal`.
#' @param s See [coef.sglssnal()].
#' @return List of `x`, a matrix with one column per element of `s`, and `x0`,
#'   the matching intercepts. With `s = NULL`, those of the fit itself.
#' @noRd
solution_at <- function(object, s) {
  if (is.null(s)) {
    return(list(x = object$x, x0 = object$x0))
  }
  if (is.character(s)) {
    index <- selected_lambda_id(object, s)
    x <- object$x[, index, drop = FALSE]
    colnames(x) <- s
    return(list(x = x, x0 = object$x0[index]))
  }
  stopifnot(
    "s must be NULL, \"lambda.min\", \"lambda.1se\", or nonnegative numbers" =
      is.numeric(s) && length(s) > 0 && all(is.finite(s)) && all(s >= 0)
  )
  s <- as.numeric(s)
  warn_outside_path(object, s)

  at <- interpolate_path(object$lambda, s)
  x <- object$x[, at$left, drop = FALSE]
  if (any(at$weight < 1)) {
    # Lambdas on the path have weight 1 and so keep their exact solution.
    w <- at$weight
    x <- x %*% Matrix::Diagonal(x = w) +
      object$x[, at$right, drop = FALSE] %*% Matrix::Diagonal(x = 1 - w)
    x <- Matrix::drop0(x)
  }
  dimnames(x) <- list(rownames(object$x), paste0("s=", vapply(s, format, "")))
  list(
    x = x,
    x0 = at$weight * object$x0[at$left] + (1 - at$weight) * object$x0[at$right]
  )
}

#' Path indices of the lambdas that cross-validation selected
#' @param s Character vector of `"lambda.min"` and `"lambda.1se"`.
#' @noRd
selected_lambda_id <- function(object, s) {
  if (!all(s %in% c("lambda.min", "lambda.1se"))) {
    stop("a character `s` must be \"lambda.min\" or \"lambda.1se\"", call. = FALSE)
  }
  if (is.null(object$cv_info)) {
    stop(
      "`s = \"", s[1], "\"` needs a cross-validated fit from cv.sglssnal()",
      call. = FALSE
    )
  }
  if ("lambda.1se" %in% s && is.null(object$cv_info$cv_lambda_1se_id)) {
    stop(
      "this fit has no standard errors: it comes from an older version of ",
      "sglssnal. Run cv.sglssnal() again to use `s = \"lambda.1se\"`",
      call. = FALSE
    )
  }
  ids <- c(
    lambda.min = object$cv_info$cv_lambda_id,
    lambda.1se = object$cv_info$cv_lambda_1se_id
  )
  unname(ids[s])
}

#' Neighbors of each `s` on a descending path, and the weight of the left one
#' @description Values outside the path get its nearest end.
#' @noRd
interpolate_path <- function(lambda, s) {
  s <- pmin(pmax(s, lambda[length(lambda)]), lambda[1])
  # The last lambda that is at least s, and the first that is at most s.
  left <- vapply(s, function(value) sum(lambda >= value), 0L)
  right <- vapply(s, function(value) which(lambda <= value)[1], 0L)
  on_path <- lambda[left] == s
  right[on_path] <- left[on_path]
  weight <- rep(1, length(s))
  weight[!on_path] <- ((s - lambda[right]) / (lambda[left] - lambda[right]))[!on_path]
  list(left = left, right = right, weight = weight)
}

#' Warn about lambdas that the path does not reach
#' @description Above a path that starts with an all-zero solution there is
#'   nothing to warn about, since that solution holds for every larger lambda.
#' @noRd
warn_outside_path <- function(object, s) {
  largest <- object$lambda[1]
  smallest <- object$lambda[length(object$lambda)]
  # Leaves room for a lambda that was rounded in the last digits.
  outside <- s < smallest * (1 - 1e-8)
  if (any(object$x[, 1] != 0)) {
    outside <- outside | s > largest * (1 + 1e-8)
  }
  if (any(outside)) {
    warning(
      sprintf(
        paste(
          "`s` = %s is outside the fitted path (%.4g to %.4g); using the nearest",
          "fitted lambda. Refit with `lambda` covering it for the solution there."
        ),
        paste(vapply(s[outside], format, ""), collapse = ", "), smallest, largest
      ),
      call. = FALSE
    )
  }
}

#' Standard error of the cross-validation error, and the one-standard-error rule
#' @param fold_err Matrix of squared errors summed over each fold, with one row
#'   per fold and one column per lambda (in descending order).
#' @param fold_sizes Number of observations in each fold.
#' @return List of `cvm` and its standard error `cvsd`, both on the scale of a sum
#'   over all observations, and the indices `min` and `one_se`. As in glmnet, the
#'   standard error comes from the spread of the folds' mean squared errors,
#'   weighted by fold size.
#' @noRd
cv_statistics <- function(fold_err, fold_sizes) {
  n <- sum(fold_sizes)
  cvm <- colSums(fold_err)
  spread <- sweep(fold_err / fold_sizes, 2, cvm / n)^2
  cvsd <- n * sqrt(colSums(spread * fold_sizes) / n / (length(fold_sizes) - 1))
  min_id <- which.min(cvm)
  list(
    cvm = cvm,
    cvsd = cvsd,
    min = min_id,
    one_se = which(cvm <= cvm[min_id] + cvsd[min_id])[1]
  )
}

#' Product of a data matrix and a fit's coefficients
#' @description A matrix of class "AsIs", such as `riboflavin$A`, makes Matrix's
#'   `%*%` methods call each other without end, so that class is dropped first.
#' @noRd
times_solution <- function(A, x) {
  if (is.matrix(A) && inherits(A, "AsIs")) {
    class(A) <- setdiff(class(A), "AsIs")
  }
  A %*% x
}
