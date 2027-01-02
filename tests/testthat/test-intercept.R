# Largest violation of the optimality conditions of
#   min 1/(2n) * ||b - x0 - Ax||^2 + penalty(x),
# computed from the returned coefficients alone rather than from the solver's
# own convergence report. Assumes standardize = FALSE and default pfgroup.
kkt_residual <- function(fit, i, A, b, group) {
  x <- fit$x[, i]
  r <- as.numeric(b - fit$x0[i] - A %*% x)
  lam1 <- length(b) * fit$alpha * fit$lambda[i]
  lam2 <- length(b) * (1 - fit$alpha) * fit$lambda[i]

  v <- x + as.numeric(Matrix::crossprod(A, r))
  prox <- sign(v) * pmax(abs(v) - lam1, 0)
  for (g in unique(group)) {
    idx <- group == g
    grp_norm <- sqrt(sum(prox[idx]^2))
    if (grp_norm > 0) {
      prox[idx] <- prox[idx] * max(0, 1 - lam2 * sqrt(sum(idx)) / grp_norm)
    }
  }
  max(abs(sum(r)), abs(x - prox))
}

make_data <- function(n = 80, p = 120, col_mean = 3) {
  A <- matrix(rnorm(n * p), n, p) + col_mean
  b <- as.numeric(A[, 1:5] %*% c(1, -1, 1, 0.5, 1)) + rnorm(n) + 3
  list(A = A, b = b, group = rep(seq_len(p / 10), each = 10))
}

test_that("intercept fit is optimal when columns of A are not centered", {
  set.seed(1)
  # Column means that differ in sign and size, then one shared large offset
  for (col_mean in list(rep(rnorm(120, sd = 5), each = 80), 1e4)) {
    d <- make_data(col_mean = col_mean)
    for (stopopt in 1:4) {
      fit <- sglssnal(d$A, d$b, d$group,
        lambda = c(40, 10, 2) / 80, alpha = 0.5,
        standardize = FALSE, stoptol = 1e-10, stopopt = stopopt, verbose = 0L
      )
      expect_true(all(vapply(fit$info, `[[`, "", "msg") == "converged"))
      expect_gt(sum(fit$x[, 3] != 0), 5)
      for (i in 1:3) {
        expect_lt(kkt_residual(fit, i, d$A, d$b, d$group), 1e-4)
      }
    }
  }
})

test_that("intercept fit equals a no-intercept fit on centered data", {
  set.seed(2)
  d <- make_data()
  scale_A <- apply(d$A, 2, function(a) sqrt(mean((a - mean(a))^2)))
  A_centered <- scale(sweep(d$A, 2, scale_A, "/"), scale = FALSE)
  attr(A_centered, "scaled:center") <- NULL

  fit <- sglssnal(d$A, d$b, d$group,
    nlambda = 10, lambda_min_ratio = 0.01, alpha = 0.5,
    stoptol = 1e-10, verbose = 0L
  )
  centered <- sglssnal(A_centered, d$b - mean(d$b), d$group,
    lambda = fit$lambda, alpha = 0.5, intercept = FALSE, standardize = FALSE,
    stoptol = 1e-10, verbose = 0L
  )

  x_centered <- as.matrix(centered$x) / scale_A
  expect_equal(as.matrix(fit$x), x_centered, tolerance = 1e-6, ignore_attr = TRUE)
  expect_equal(
    fit$x0, mean(d$b) - as.numeric(colMeans(d$A) %*% x_centered),
    tolerance = 1e-6
  )
  expect_equal(fit$obj, centered$obj, tolerance = 1e-6)
  expect_equal(
    vapply(fit$info, `[[`, 0, "mse"), vapply(centered$info, `[[`, 0, "mse"),
    tolerance = 1e-6
  )
})

test_that("intercept fit is optimal for sparse A and agrees with dense A", {
  set.seed(3)
  A <- Matrix::rsparsematrix(80, 120, 0.2, rand.x = function(k) rexp(k) + 1)
  b <- as.numeric(A[, 1:5] %*% rep(1, 5)) + rnorm(80)
  group <- rep(1:12, each = 10)
  fit_one <- function(A) {
    sglssnal(A, b, group,
      lambda = c(20, 5, 1) / 80, alpha = 0.5,
      standardize = FALSE, stoptol = 1e-10, verbose = 0L
    )
  }

  sparse <- fit_one(A)
  dense <- fit_one(as.matrix(A))
  for (i in 1:3) {
    expect_lt(kkt_residual(sparse, i, A, b, group), 1e-5)
  }
  expect_equal(sparse$x, dense$x, tolerance = 1e-6, ignore_attr = TRUE)
  expect_equal(sparse$x0, dense$x0, tolerance = 1e-6)
})

test_that("a warm start y0 that does not sum to zero still gives the optimum", {
  set.seed(4)
  d <- make_data()
  fit <- sglssnal(d$A, d$b, d$group,
    lambda = 5 / 80, alpha = 0.5, standardize = FALSE, stoptol = 1e-10, verbose = 0L,
    y0 = rep(7, 80), z0 = rep(0, 120), x0 = rep(1, 120)
  )
  expect_lt(kkt_residual(fit, 1, d$A, d$b, d$group), 1e-5)
})

test_that("predict() uses each lambda's own intercept", {
  set.seed(5)
  d <- make_data(n = 30, p = 20)
  fit <- sglssnal(d$A, d$b, d$group,
    lambda = c(4, 1, 0.2), alpha = 0.5, verbose = 0L
  )
  pred <- predict(fit, d$A)
  expect_equal(dim(pred), c(30L, 3L))
  for (i in 1:3) {
    expect_equal(
      as.numeric(pred[, i]),
      fit$x0[i] + as.numeric(d$A %*% fit$x[, i])
    )
    expect_equal(mean((d$b - pred[, i])^2), fit$info[[i]]$mse)
  }
})
