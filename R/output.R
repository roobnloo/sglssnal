# Helpers behind the `verbose` argument and the convergence warnings.

#' Whether each lambda of a fit converged
#' @noRd
converged <- function(fit) {
  vapply(fit$info, function(info) info$msg == "converged", logical(1))
}

#' Warn once about every lambda of a fit that did not converge
#' @description The condition class lets cv.sglssnal() silence this for its
#'   individual fits without hiding other warnings.
#' @noRd
warn_not_converged <- function(fit, maxit) {
  failed <- which(!converged(fit))
  if (length(failed) == 0) {
    return(invisible())
  }
  shown <- utils::head(failed, 5)
  signal_not_converged(sprintf(
    "sglssnal() did not converge within maxit = %d iteration%s at %d of %d lambda value%s: %s%s.",
    as.integer(maxit), if (maxit != 1) "s" else "",
    length(failed), length(fit$lambda), if (length(fit$lambda) != 1) "s" else "",
    paste(sprintf("%.4g", fit$lambda[shown]), collapse = ", "),
    if (length(failed) > length(shown)) ", ..." else ""
  ))
}

#' Warn once about non-convergence anywhere in a cross-validation
#' @param full Number of lambdas that did not converge on the full data.
#' @param folds The same count for each fold.
#' @noRd
warn_cv_not_converged <- function(full, folds, nlambda) {
  if (full == 0 && all(folds == 0)) {
    return(invisible())
  }
  signal_not_converged(sprintf(
    paste(
      "cv.sglssnal() had fits that did not converge: %d of %d on the full data",
      "and %d of %d across the folds."
    ),
    full, nlambda, sum(folds), nlambda * length(folds)
  ))
}

signal_not_converged <- function(text) {
  warning(warningCondition(
    paste(text, "Consider a larger `maxit` or `stoptol`."),
    class = "sglssnal_not_converged"
  ))
}

#' Header and rows of the table printed at verbose = 2
#' @noRd
path_header <- function() {
  sprintf(
    "%5s  %10s  %8s  %12s  %8s  %5s  %8s  %s\n",
    "", "lambda", "nonzero", "objective", "relgap", "iter", "seconds", "status"
  )
}

path_row <- function(i, lambda, nonzero, objective, relgap, iter, seconds, status) {
  sprintf(
    "%5d  %10.4g  %8d  %12.5e  %8.2e  %5d  %8.2f  %s\n",
    i, lambda, nonzero, objective, relgap, iter, seconds, status
  )
}

#' Explanation of the columns printed at verbose = 3
#' @noRd
trace_legend <- function() {
  paste0(
    "\n",
    "Outer rows, one per augmented Lagrangian iteration:\n",
    "  pinf, dinf       relative primal and dual infeasibility\n",
    "  relgap           relative duality gap\n",
    "  primal, dual     objective values\n",
    "  sigma            penalty parameter\n",
    "Newton rows, indented above the outer row they lead to:\n",
    "  objective        value of the subproblem being maximized\n",
    "  grad, tol        relative gradient norm and the value it must fall below\n",
    "  dinf             relative dual infeasibility\n",
    "  lin.tol, lin.res target and final residual of the Newton linear system\n",
    "  lin.it           iterations spent on it (0 if solved directly)\n",
    "  active           number of active coefficients\n",
    "  step, halved     step size, line search halvings, and how the search ended\n"
  )
}
