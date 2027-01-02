# Distance from satisfying the optimality conditions of the full problem, which
# hold exactly when x is a fixed point of a proximal gradient step.
kkt_residual <- function(A, b, group, x, lambda, alpha) {
  v <- x + as.numeric(Matrix::crossprod(A, b - as.numeric(A %*% x))) / length(b)
  v <- sign(v) * pmax(abs(v) - alpha * lambda, 0)
  norms <- sqrt(as.numeric(tapply(v^2, group, sum)))
  weights <- sqrt(as.numeric(table(group)))
  keep <- pmax(1 - (1 - alpha) * lambda * weights / pmax(norms, 1e-300), 0)
  sqrt(sum((x - v * keep[match(group, sort(unique(group)))])^2)) /
    (1 + sqrt(sum(x^2)))
}

simulate <- function(n, p, density = 1) {
  A <- if (density < 1) {
    as.matrix(Matrix::rsparsematrix(n, p, density))
  } else {
    matrix(rnorm(n * p), n, p)
  }
  group <- sample(rep(seq_len(p / 10), each = 10)) * 3 - 50
  beta <- numeric(p)
  beta[sample(p, 20)] <- rnorm(20, sd = 3)
  list(A = A, b = as.numeric(A %*% beta) + rnorm(n), group = group)
}

test_that("fits on a working set of groups solve the full problem", {
  set.seed(1)
  d <- simulate(80, 1500, 0.9)
  for (A in list(d$A, Matrix::Matrix(d$A, sparse = TRUE))) {
    # The steps in lambda are large, so that the strong rule makes mistakes.
    lambda <- max(abs(crossprod(d$A, d$b))) / 80 * c(1, 0.5, 0.1, 0.02)
    fit <- sglssnal(
      A, d$b, d$group,
      lambda = lambda, alpha = 0.5, intercept = FALSE,
      standardize = FALSE, stoptol = 1e-9, verbose = 0
    )
    expect_gt(sum(fit$x[, 4] != 0), 20)
    for (i in seq_along(lambda)) {
      expect_lt(
        kkt_residual(A, d$b, d$group, fit$x[, i], lambda[i], 0.5), 1e-6
      )
      # The dual variables cover the groups left out as well.
      expect_equal(
        fit$z[, i], -as.numeric(crossprod(d$A, fit$y[, i])),
        tolerance = 1e-7
      )
    }
  }
})

test_that("a working set gives the same path as all of A", {
  set.seed(2)
  d <- simulate(60, 1800)
  padded <- cbind(d$A, matrix(0, 60, 1800)) # never active, so always left out
  group <- c(d$group, max(d$group) + rep(1:180, each = 10))
  lambda <- max(abs(crossprod(d$A, d$b))) / 60 * c(0.1, 0.05, 0.02)
  args <- list(b = d$b, lambda = lambda, alpha = 0.3, stoptol = 1e-10, verbose = 0)
  fit <- do.call(sglssnal, c(list(d$A, group = d$group), args))
  fit_padded <- do.call(sglssnal, c(list(padded, group = group), args))
  expect_equal(
    unname(as.matrix(fit_padded$x))[1:1800, ], unname(as.matrix(fit$x)),
    tolerance = 1e-6
  )
  expect_true(all(fit_padded$x[-(1:1800), ] == 0))
  expect_equal(fit_padded$obj, fit$obj, tolerance = 1e-8)
})

test_that("more than 65,535 columns work", {
  set.seed(3)
  p <- 70000
  A <- Matrix::rsparsematrix(40, p, 0.05)
  b <- as.numeric(A[, 1:5] %*% rep(5, 5)) + rnorm(40)
  fit <- sglssnal(
    A, b, rep(seq_len(p / 10), each = 10),
    nlambda = 5, lambda_min_ratio = 0.05, alpha = 0.5, verbose = 0
  )
  expect_equal(dim(fit$x), c(p, 5L))
  expect_true(any(fit$x[, 5] != 0))
})

test_that("the Gram cache gives the same solution as starting from scratch", {
  set.seed(4)
  n <- 900
  p <- 800
  A <- matrix(rnorm(n * p), n, p)
  b <- as.numeric(A %*% rnorm(p)) + rnorm(n)
  group <- rep(1:80, each = 10)
  lambda <- max(abs(crossprod(A, b))) / 900 * c(0.3, 0.1, 0.03, 0.003)
  fit_at <- function(lambda) {
    sglssnal(
      A, b, group,
      lambda = lambda, alpha = 0.5, stoptol = 1e-10, verbose = 0
    )
  }
  path <- fit_at(lambda)
  expect_gt(sum(path$x[, 4] != 0), 500) # enough for the iterative solver
  for (i in seq_along(lambda)) {
    expect_equal(path$x[, i], fit_at(lambda[i])$x[, 1], tolerance = 1e-6)
  }
})

test_that("the capped iterations of solver 1 match a direct solve", {
  set.seed(5)
  n <- 900
  p <- 2000
  A <- Matrix::rsparsematrix(n, p, 0.005)
  rhs <- rnorm(n)
  rhs <- rhs - mean(rhs)
  u <- rnorm(p)
  gs <- group_structure(p, rep(1:200, each = 10), rep(1, 200))
  # n + 1 selects solver 1. Only a sparse A gets iterations there.
  solve_with <- function(interface, A, maxit) {
    interface(
      A, rhs, u, 0.1, 0.2, gs,
      density = n + 1L, sig = 1,
      par = list(tol = 1e-10, maxit = maxit, precond = 0), center = TRUE
    )
  }
  iterative <- solve_with(conjgrad_linsolver_interface, A, 500)
  direct <- solve_with(conjgrad_linsolver_interface_dense, as.matrix(A), 500)
  expect_gt(length(iterative$resnrm), 1)
  expect_equal(length(direct$resnrm), 1)
  expect_equal(iterative$dy, direct$dy, tolerance = 1e-8)
})

test_that("shift_scale_columns() does what sweep() does", {
  A <- matrix(c(1:6, 9), 7, 3, dimnames = list(NULL, letters[1:3]))
  shift <- c(1, 0, -2)
  scale <- c(2, 1, 0.5)
  expect_identical(
    shift_scale_columns(A, shift, scale), sweep(sweep(A, 2, shift), 2, scale, "/")
  )
})
