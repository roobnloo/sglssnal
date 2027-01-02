#' Fit one lambda after another on the columns that matter
#' @description At a solution, most groups of a wide `A` are zero, and they stay
#'   zero if they are left out of the problem. So each lambda is solved on a
#'   working set of groups: those active so far, and those the sequential strong
#'   rule of Tibshirani et al. (2012) keeps. The rule can be wrong, so the
#'   optimality conditions of the groups left out are checked afterward, and the
#'   fit is repeated with any that fail. The result therefore solves the full
#'   problem, to the same tolerance.
#'
#'   Once the working set holds more than half of the columns, all of `A` is
#'   used. The same goes for a small `A` from the start.
#' @param A,b,center,parmain As the C++ solver takes them.
#' @param group,pfgroup As for [sglssnal()].
#' @param gs Their group_structure().
#' @return A function(lambda1, lambda2, y, z, x) that returns what the C++ solver
#'   does for all of `A`, given the penalties and a starting point. Call it with
#'   decreasing penalties.
#' @noRd
path_solver <- function(A, b, group, pfgroup, gs, center, parmain) {
  p <- ncol(A)
  sparse <- inherits(A, "sparseMatrix")
  gradient_at <- function(residual) {
    if (sparse) as.numeric(crossprod(A, residual)) else trans_times(A, residual)
  }
  solve_cpp <- if (sparse) sglssnal_main_interface else sglssnal_main_interface_dense
  cache <- new_gram_cache()

  run <- function(A, gs, lambda1, lambda2, y, z, x) {
    result <- solve_cpp(A, b, lambda1, lambda2, gs, parmain, y, z, x, center, cache)
    # The penalty parameter that suited this fit is a good guess for the next
    # one, which then takes fewer steps. Not with matrix-free steps: a larger
    # parameter makes their systems harder, which costs more than it saves.
    parmain$sigma_start <<- if (!result$info$matrix_free) 0.04 * result$info$sigma
    # At a tight stoptol, rounding errors limit how large it may be. The limit
    # found for this fit spares the next one from running into it again, and is
    # raised a little each time in case it was too strict.
    parmain$sigma_max <<- min(1.05 * result$info$sigma_max, 1e6)
    result
  }

  code <- match(group, sort(unique(group)))
  members <- split(seq_len(p), code)
  # Armadillo cannot hold a larger sparse matrix, so then a working set is the
  # only way.
  too_large <- sparse && as.numeric(nrow(A)) * p >= 2^32
  # Keeping a working set takes a few milliseconds per lambda, which a product
  # with a small A is not worth.
  stored <- if (sparse) Matrix::nnzero(A) else length(A)
  screening <- stored + 10 * p >= 1e5 || too_large
  cols <- integer(0) # the working set; only ever appended to
  A_sub <- gs_sub <- NULL
  previous <- NULL # penalties and gradient at the last solution

  add_groups <- function(groups) {
    new <- unlist(members[groups], use.names = FALSE)
    if (length(cols) + length(new) > p / 2 && !too_large) {
      screening <<- FALSE
      A_sub <<- gs_sub <<- NULL
      cache <<- new_gram_cache()
      return()
    }
    A_new <- A[, new, drop = FALSE]
    A_sub <<- if (is.null(A_sub)) A_new else cbind(A_sub, A_new)
    cols <<- c(cols, new)
    gs_sub <<- group_structure(
      length(cols), code[cols], pfgroup[sort(unique(code[cols]))]
    )
  }

  function(lambda1, lambda2, y, z, x) {
    if (!screening) {
      result <- run(A, gs, lambda1, lambda2, y, z, x)
      result$info$iter_all <- result$info$iter
      return(result)
    }

    # Groups that are zero in `v` and in the working set are of no interest.
    outside <- function(v) setdiff(unique(code[v != 0]), unique(code[cols]))
    gradient <- previous$gradient
    l1 <- lambda1
    l2 <- lambda2
    if (is.null(previous)) {
      gradient <- gradient_at(if (any(x != 0)) -y else b)
    } else {
      # The strong rule assumes that the gradient changes no faster than lambda.
      # Its bound is too low to be of use after a large step in lambda.
      l1 <- max(2 * l1 - previous$lambda1, l1 / 2)
      l2 <- max(2 * l2 - previous$lambda2, l2 / 2)
    }
    add <- union(outside(x), outside(prox(gradient, l1, l2, gs)))
    if (length(cols) == 0 && length(add) == 0) {
      add <- code[which.max(abs(gradient))]
    }

    iter <- 0
    repeat {
      if (length(add) > 0) {
        add_groups(add)
      }
      if (!screening) {
        result <- run(A, gs, lambda1, lambda2, y, z, x)
        result$info$iter_all <- iter + result$info$iter
        return(result)
      }
      result <- run(A_sub, gs_sub, lambda1, lambda2, y, z[cols], x[cols])
      iter <- iter + result$info$iter

      # Back to all of A. For a group left out, the best z is the projection of
      # the gradient, and what that leaves over is its dual infeasibility.
      gradient <- -gradient_at(result$y)
      excess <- prox(gradient, lambda1, lambda2, gs)
      excess[cols] <- 0
      x <- numeric(p)
      x[cols] <- result$x
      z <- gradient - excess
      z[cols] <- result$z
      y <- result$y
      if (sqrt(sum(excess^2)) <= 0.1 * parmain$stoptol * (1 + sqrt(min(sum(x^2), sum(z^2))))) {
        break
      }
      add <- outside(excess)
    }

    previous <<- list(lambda1 = lambda1, lambda2 = lambda2, gradient = gradient)
    result$x <- x
    result$z <- z
    result$info$iter_all <- iter
    result
  }
}
