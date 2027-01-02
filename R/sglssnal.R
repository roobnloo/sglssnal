#' Run Sparse-Group Lasso via Semismooth Newton Augmented Lagrangian
#' @description Fits a sparse-group lasso model using
#'   second-order information to solve the dual problem.
#'   The penalty function is given by
#'   \deqn{\Phi(x) = \alpha\lambda ||x||_1 + (1-\alpha)\lambda \sum_{i=1}^g w_i ||x_{G_i}||_2}
#'   where \eqn{G_i} is the \eqn{i}-th group, \eqn{w_i} its penalty factor,
#'   and \eqn{\alpha \in [0, 1]} mixes the \eqn{\ell_1} and group \eqn{\ell_2} penalties.
#'   The primal problem is given by
#'   \deqn{\min_{x \in \mathbb{R}^p}\; \frac{1}{2n} ||Ax - b||_2^2 + \Phi(x)}
#'   while the dual problem has the form
#'   \deqn{\begin{matrix}
#'   \max_{y \in \mathbb{R}^n, z \in \mathbb{R}^p}\; -\langle b, y\rangle - \frac{n}{2}||y||_2^2 - \Phi^\ast(z) \\
#'   \text{s.t.}\; A^\top y + z = 0
#'   \end{matrix}}
#'   where \eqn{\Phi^\ast(z)} denotes the Fenchel conjugate of \eqn{\Phi}.
#'   This is the scale of `glmnet`: a given `lambda` means the same penalty
#'   relative to the data for any number of rows.
#'   The algorithm is based on the work of Zhang et al. (2020).
#' @param A \eqn{n \times p} design matrix.
#' @param b \eqn{n} response vector.
#' @param group Length-\eqn{p} group-membership vector: `group[j]` is the
#'   group id of column `j` of `A`. Group ids may be any atomic vector
#'   (integer, character, or factor) and need not be contiguous or sorted;
#'   groups are formed from `sort(unique(group))`.
#' @param lambda Vector of penalty parameters or a single value. If `NULL`, a
#'   path is automatically generated from the smallest lambda at which the
#'   all-zero solution is optimal down to that value times
#'   `lambda_min_ratio`. The path is fit using warm starts from larger to
#'   smaller lambda values.
#' @param alpha Determines the relative weight of the \eqn{\ell_1} and
#'   group \eqn{\ell_2} penalty. Must be in \eqn{[0, 1]}. Default is `0.05`.
#' @param nlambda Number of lambda values to use when `lambda` is `NULL`. Default is 100.
#' @param lambda_min_ratio Minimum ratio of the smallest to largest lambda when `lambda` is `NULL`.
#'   Default is `0.01` if `A` has fewer rows than columns, where smaller values
#'   lead to fits that nearly interpolate `b`, and `1e-4` otherwise.
#' @param pfgroup Penalty factor for each group in the group lasso, ordered
#'   by `sort(unique(group))`. Default is `sqrt(table(group))`, the
#'   standard group-lasso convention (Yuan & Lin 2006).
#' @param standardize Whether to scale the columns of `A` to unit variance
#'   (with denominator `n`, as in `glmnet`) while fitting. Coefficients are
#'   always returned on the original scale. Default is `TRUE`. See the section
#'   on other packages.
#' @param intercept Whether to fit an unpenalized intercept. This is equivalent
#'   to centering `b` and the columns of `A`, except that a sparse `A` is
#'   centered implicitly and stays sparse. Default is `TRUE`.
#' @param stoptol Tolerance for stopping criteria. Default is `1e-6`.
#' @param stopopt Stopping criteria. 1: relative duality gap and feasibility,
#'   2: KKT conditions, 3: dual feasibility and relative duality gap,
#'   4: dual feasibility and absolute duality gap. Default is `2L`.
#' @param verbose How much progress to print while fitting: `0` (default) is
#'   silent; `1` shows a progress bar over the lambda path; `2` prints one row
#'   per lambda instead; `3` prints the solver's full iteration trace, preceded
#'   by a legend. All of it goes to standard output. At any level, a warning is
#'   issued if some lambdas did not converge.
#' @param maxit Maximum number of iterations. Default is `5000L`.
#' @param Lip Lipschitz constant for the step size.
#'   Automatically computed as the maximum eigenvalue of AA' if `NULL`,
#'   where the columns of A are centered if `intercept = TRUE`.
#' @param y0 optional initialization vector for dual variable `y`, as returned in a fit
#' @param z0 optional initialization vector for dual variable `z`, as returned in a fit
#' @param x0 optional initialization vector for primal variable `x`, as returned in a fit
#' @return List of class `sglssnal` containing the following components:
#' * `obj`: Matrix containing primal and dual objective values for each lambda.
#' * `x`: Matrix of primal variables, with each column corresponding to a lambda.
#' * `x0`: Vector of intercept values for each lambda.
#' * `y`: Matrix of y dual variables, with each column corresponding to a lambda.
#' * `z`: Matrix of z dual variables, with each column corresponding to a lambda.
#' * `info`: List containing information about the optimization process for each lambda.
#' * `lambda`: Vector of lambda values used.
#' * `group`, `pfgroup`, `standardize`: The arguments of the same name.
#' * `call`: The matched call.
#' @seealso [print.sglssnal()] and [summary.sglssnal()] to inspect a fit.
#' @importFrom Rcpp sourceCpp
#' @importFrom methods rbind2
#' @useDynLib sglssnal
#' @section The scale of lambda in other packages:
#'   With `standardize = TRUE` or `FALSE`, `lambda` means the same as in `glmnet`
#'   with the same setting, so that a fit with `alpha = 1` is the same lasso fit.
#'
#'   `sparsegl` divides the loss by \eqn{2n} too, so `lambda` means the same with
#'   `standardize = FALSE` in both packages. But its default standardizes columns
#'   to unit norm, without centering them, which puts `lambda` on another scale:
#'   for columns with mean zero, its `lambda` is the one here divided by
#'   \eqn{\sqrt{n}}. To compare the two packages, standardize the columns of `A`
#'   beforehand and use `standardize = FALSE` in both.
#' @references Zhang, Y., Zhang, N., Sun, D., & Toh, K. C. (2020).
#'   \emph{An efficient Hessian based algorithm for solving large-scale
#'   sparse group Lasso problems.} Mathematical Programming, 179, 223-263.
#'   \doi{https://doi.org/10.1007/s10107-018-1329-6}.
#' @examples
#' set.seed(1)
#' n <- 50
#' p <- 20
#' A <- matrix(rnorm(n * p), n, p)
#' bstar <- c(rnorm(5), rep(0, p - 5))
#' b <- as.numeric(A %*% bstar + rnorm(n, sd = 0.1))
#' group <- rep(1:4, each = 5)
#'
#' fit <- sglssnal(A, b, group, lambda = 0.5, alpha = 0.5)
#' coef(fit)
#' @export
sglssnal <- function(
  A, b, group, lambda = NULL,
  nlambda = 100, lambda_min_ratio = if (nrow(A) < ncol(A)) 0.01 else 1e-4, alpha = 0.05,
  pfgroup = sqrt(as.numeric(table(group))), intercept = TRUE,
  standardize = TRUE, stoptol = 1e-6, stopopt = 2L,
  verbose = 0L, maxit = 5000L, Lip = NULL,
  y0 = NULL, z0 = NULL, x0 = NULL
) {
  call <- match.call()
  # Validate inputs before crossprod(A, b) below, which errors
  # uninformatively on a shape mismatch.
  stopifnot("length(alpha) must be 1" = length(alpha) == 1)
  stopifnot("alpha must be in [0, 1]" = alpha >= 0 & alpha <= 1)
  stopifnot("verbose must be one of 0, 1, 2, or 3" = verbose %in% c(0L, 1L, 2L, 3L))
  stopifnot("nrow(A) must be equal to length(b)" = nrow(A) == length(b))
  stopifnot("A must have at least one row and one column" = nrow(A) > 0 && ncol(A) > 0)
  stopifnot(
    "A must not contain missing, NaN, or infinite values" =
      if (inherits(A, "sparseMatrix")) all(is.finite(A@x)) else all(is.finite(A))
  )
  stopifnot("b must not contain missing, NaN, or infinite values" = all(is.finite(b)))
  stopifnot("length(group) must be equal to ncol(A)" = length(group) == ncol(A))
  if (!has_signal(A, intercept)) {
    stop(if (intercept) {
      "every column of A is constant, so there is nothing to fit besides the intercept"
    } else {
      "every entry of A is zero, so there is nothing to fit"
    })
  }
  stopifnot("stopopt must be one of 1, 2, 3, or 4" = stopopt %in% c(1L, 2L, 3L, 4L))
  stopifnot("length(maxit) must be 1" = length(maxit) == 1)
  stopifnot("maxit must be a positive integer" = maxit > 0 & maxit == round(maxit))
  stopifnot("stoptol must be a positive number" = stoptol > 0)

  n <- length(b)
  p <- ncol(A)

  # Preprocessing steps. Must happen before lambda-path generation below,
  # since lam_max is derived from crossprod(A, b) and needs to see the
  # same centered b / standardized A the solver actually fits.
  b_mean <- mean(b)
  if (intercept) {
    b <- b - b_mean
  }

  # The solver minimizes 1/2 ||Ax - b||^2 + penalty, over columns of unit norm
  # if they are standardized. Dividing by n and giving the columns unit variance
  # instead amounts to another unit of lambda, so the solver stays as it is and
  # its results are converted: lambda here times lambda_unit is its lambda.
  A_scale <- if (standardize) sqrt(n) * column_sd(A) else rep(1, p)
  lambda_unit <- if (standardize) sqrt(n) else n

  # The solver centers the columns of A implicitly, which keeps a sparse A
  # sparse. Doing it explicitly for a dense A avoids the cancellation error
  # that causes when column means are orders of magnitude above the spread.
  A_mean <- numeric(p)
  if (!inherits(A, "sparseMatrix")) {
    if (intercept) {
      A_mean <- Matrix::colMeans(A)
    }
    if (intercept || standardize) {
      A <- shift_scale_columns(A, A_mean, A_scale)
    }
    A_mean <- A_mean / A_scale
  } else if (standardize) {
    A_colnames <- colnames(A)
    A <- A %*% Matrix::Diagonal(x = 1 / A_scale)
    colnames(A) <- A_colnames
  }

  gs <- group_structure(p, group, pfgroup)

  # Generate lambda sequence if lambda is NULL
  if (is.null(lambda)) {
    if (length(nlambda) != 1 || nlambda <= 0 || nlambda != round(nlambda)) {
      stop("nlambda must be a positive integer")
    }
    lam_max <- lambda_max(as.numeric(crossprod(A, b)), group, alpha, pfgroup) /
      lambda_unit
    lambda <- lam_max *
      exp(seq(log(1), log(lambda_min_ratio), length.out = nlambda))
  }

  # Convert lambda to a vector if it's a single value
  if (length(lambda) == 1) {
    lambda <- c(lambda)
  }

  # Sort lambda in descending order for the regularization path
  lambda <- sort(lambda, decreasing = TRUE)
  nlambda <- length(lambda)

  stopifnot("lambda values must be positive" = all(lambda > 0))

  # Prepare matrices for storing results
  x_mat <- matrix(0, nrow = p, ncol = nlambda)
  x0_vec <- numeric(nlambda)
  z_mat <- matrix(0, nrow = p, ncol = nlambda)

  # Initialize warm start variables
  y <- rep(0, n)
  z <- rep(0, p)
  x <- rep(0, p)

  if (!is.null(y0) && !is.null(z0) && !is.null(x0)) {
    if (length(y0) == n && length(z0) == p && length(x0) == p) {
      y <- y0 * n
      z <- z0 * lambda_unit
      x <- x0 * A_scale
    } else {
      stop(sprintf(
        "y0, z0, and x0 must have dimensions %d, %d, and %d respectively.",
        n, p, p
      ))
    }
  }

  vnames <- colnames(A)
  if (is.null(vnames)) {
    vnames <- paste("V", seq_len(p), sep = "")
  }

  # From here on, a tall A is replaced by an equivalent dense one with about p
  # rows. The solver must then not center A, which has already been done: the
  # means of the new rows have no meaning.
  # Dual feasibility for the unpenalized intercept is sum(y) = 0.
  y_start <- if (intercept) y - mean(y) else y
  small <- NULL
  if (is.matrix(A) && should_compress(n, p, nlambda)) {
    small <- compress_rows(A, b, y_start)
  } else if (inherits(A, "sparseMatrix") &&
    should_compress_sparse(n, p, Matrix::nnzero(A), nlambda)) {
    small <- compress_rows_sparse(A, b, y_start, center = intercept)
  }
  center <- intercept
  if (!is.null(small)) {
    A <- small$A
    b <- small$b
    y <- small$y
    A_mean <- A_mean + small$A_mean
    center <- FALSE
  }
  y_mat <- matrix(0, nrow = length(b), ncol = nlambda)

  if (is.null(Lip)) {
    # A dense A has already been centered above.
    Lip <- compute_lip(A, center = center && inherits(A, "sparseMatrix"))
  }

  parmain <- list(
    stoptol = stoptol,
    Lip = Lip,
    maxit = maxit,
    stopopt = stopopt,
    trace = verbose >= 3L,
    p = p
  )

  solve_at <- path_solver(A, b, group, pfgroup, gs, center, parmain)

  # Store info for all lambda values
  all_info <- list()
  all_obj <- matrix(0,
    nrow = 2, ncol = nlambda,
    dimnames = list(c("primal objective", "dual objective"), NULL)
  )

  pb <- NULL
  if (verbose == 1L) {
    pb <- utils::txtProgressBar(min = 0, max = nlambda, style = 3)
    on.exit(close(pb), add = TRUE)
  } else if (verbose >= 2L) {
    cat(sprintf(
      "n = %d, p = %d, groups = %d, alpha = %g, stoptol = %g\n",
      n, p, length(unique(group)), alpha, stoptol
    ))
    if (verbose == 2L) {
      cat(path_header())
    } else {
      cat(sprintf("Lipschitz constant = %.3g\n", Lip), trace_legend(), sep = "")
    }
  }

  # Loop through lambda values
  for (i in 1:nlambda) {
    lambda1 <- alpha * lambda[i] * lambda_unit
    lambda2 <- (1 - alpha) * lambda[i] * lambda_unit
    if (verbose >= 3L) {
      cat(sprintf(
        "\nlambda %d of %d: %.4g (l1 penalty %.4g, group penalty %.4g)\n",
        i, nlambda, lambda[i], lambda1 / lambda_unit, lambda2 / lambda_unit
      ))
    }

    result <- solve_at(lambda1, lambda2, y, z, x)

    # Get results for current lambda and use as warm start for next lambda
    y <- result$y
    z <- result$z
    x <- result$x

    # Apply hard threshold for numerical stability
    x[abs(x) <= .Machine$double.eps] <- 0
    nnz <- sum(x != 0)

    # Store results for current lambda
    x_mat[, i] <- x / A_scale

    y_mat[, i] <- y
    z_mat[, i] <- z / lambda_unit

    # Calculate intercept
    if (intercept) {
      x0_vec[i] <- b_mean + result$intercept - sum(A_mean * x)
    }

    # Store optimization info
    info_main <- result$info
    runhist_main <- result$runhist

    iter <- info_main$iter
    msg <- info_main$msg
    dualfeas <- runhist_main$dualfeas[iter]
    primfeas <- runhist_main$primfeas[iter]
    maxfeas <- max(primfeas, dualfeas)

    dualobj <- runhist_main$dualobj[iter] / n
    primobj <- runhist_main$primobj[iter] / n
    all_obj[1, i] <- primobj
    all_obj[2, i] <- dualobj

    all_info[[i]] <- list(
      relgap = info_main$relgap,
      iter = info_main$iter_all,
      time_seconds = info_main$ttime,
      eta = info_main$eta,
      maxfeas = maxfeas,
      nnz = nnz,
      msg = msg,
      mse = sum((b - result$Ax)^2) / n
    )

    if (verbose == 1L) {
      utils::setTxtProgressBar(pb, i)
    } else if (verbose == 2L) {
      cat(path_row(i, lambda[i], nnz, primobj, info_main$relgap, info_main$iter_all,
                   info_main$ttime, msg))
    } else if (verbose >= 3L) {
      cat(sprintf(
        "  %s after %d iteration%s, %d nonzero coefficients\n",
        msg, info_main$iter_all, if (info_main$iter_all != 1) "s" else "", nnz
      ))
    }
  }

  stepnames <- paste("s", seq_len(nlambda) - 1, sep = "")
  dimnames(x_mat) <- list(vnames, stepnames)
  x <- Matrix::drop0(x_mat)

  if (!is.null(small)) {
    y_mat <- small$expand(y_mat, x_mat * A_scale)
  }

  fit <- list(
    lambda = lambda,
    alpha = alpha,
    obj = all_obj,
    x0 = x0_vec,
    x = x,
    y = y_mat / n,
    z = z_mat,
    intercept = intercept,
    info = all_info,
    group = group,
    pfgroup = pfgroup,
    standardize = standardize,
    call = call
  )
  class(fit) <- "sglssnal"
  warn_not_converged(fit, maxit)
  return(fit)
}

#' Standard deviation of each column of A, with denominator n
#' @description As in glmnet, this does not depend on whether there is an
#'   intercept. A constant column has none, so its root mean square is used
#'   instead, or 1 if it is all zeros. Such a column has no effect on a fit with
#'   an intercept.
#' @param A n x p design matrix (dense or sparse).
#' @noRd
column_sd <- function(A) {
  n <- nrow(A)
  means <- Matrix::colMeans(A)
  if (inherits(A, "sparseMatrix")) {
    A <- methods::as(methods::as(A, "generalMatrix"), "CsparseMatrix")
    stored <- diff(A@p)
    mean_square <- Matrix::colSums(A^2) / n
    A@x <- A@x - rep(means, stored)
    variance <- (Matrix::colSums(A^2) + (n - stored) * means^2) / n
  } else {
    moments <- column_moments(A, means)
    mean_square <- moments$mean_square
    variance <- moments$variance
  }
  # Rounding error alone gives a constant column a variance of this order.
  constant <- variance <= 1e-24 * mean_square
  variance[constant] <- mean_square[constant]
  variance[variance == 0] <- 1
  sqrt(variance)
}

#' Whether A has anything to fit: a nonzero entry or, with an intercept, a
#' column that is not constant.
#' @description Tests exact equality on A as supplied, since centering a
#'   constant column can leave rounding error instead of zeros.
#' @param A n x p design matrix (dense or sparse).
#' @param intercept Whether an intercept is fit.
#' @noRd
has_signal <- function(A, intercept) {
  if (is.matrix(A)) {
    # Nearly always settled by the first column.
    for (j in seq_len(ncol(A))) {
      if (any(A[, j] != if (intercept) A[1, j] else 0)) {
        return(TRUE)
      }
    }
    return(FALSE)
  }
  if (!intercept) {
    return(any(A != 0))
  }
  if (inherits(A, "sparseMatrix")) {
    # A partly filled column is not constant and an empty one is, so only the
    # full columns need comparing. Making just those dense costs no extra memory.
    nnz <- Matrix::colSums(A != 0)
    if (any(nnz > 0 & nnz < nrow(A))) {
      return(TRUE)
    }
    A <- as.matrix(A[, nnz == nrow(A), drop = FALSE])
  }
  any(A != rep(A[1, ], each = nrow(A)))
}
