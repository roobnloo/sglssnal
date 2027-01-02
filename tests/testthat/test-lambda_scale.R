# lambda has the units of 1/(2n) * ||b - x0 - Ax||^2 + penalty, with columns of
# unit variance if standardize = TRUE.
scale_data <- function(n, p, sparse = FALSE) {
  set.seed(1)
  A <- matrix(rnorm(n * p, rep(c(0, 3), each = n * p / 2), rep(c(1, 4), n * p / 2)), n, p)
  if (sparse) {
    A[runif(n * p) < 0.7] <- 0
  }
  b <- as.numeric(2 + A[, c(1, 2, p)] %*% c(1, -1, 2) + rnorm(n))
  if (sparse) {
    A <- Matrix::Matrix(A, sparse = TRUE)
  }
  list(A = A, b = b, group = rep(seq_len(p / 5), each = 5))
}

test_that("repeating every row leaves the solution and objective at a lambda unchanged", {
  for (sparse in c(FALSE, TRUE)) {
    for (size in list(c(30, 50), c(80, 10))) {
      d <- scale_data(size[1], size[2], sparse)
      twice <- rep(seq_len(size[1]), 2)
      for (standardize in c(TRUE, FALSE)) {
        fit <- sglssnal(
          d$A, d$b, d$group, nlambda = 4, standardize = standardize, stoptol = 1e-10
        )
        doubled <- sglssnal(
          d$A[twice, ], d$b[twice], d$group,
          lambda = fit$lambda, standardize = standardize, stoptol = 1e-10
        )
        expect_equal(as.matrix(coef(doubled)), as.matrix(coef(fit)), tolerance = 1e-6)
        expect_equal(doubled$obj, fit$obj, tolerance = 1e-6)
        expect_equal(doubled$z, fit$z, tolerance = 1e-6)
      }
    }
  }
})

test_that("shifting a column changes only the intercept", {
  d <- scale_data(30, 20)
  fit <- sglssnal(d$A, d$b, d$group, nlambda = 5, stoptol = 1e-10)
  shifted <- d$A
  shifted[, 1:5] <- shifted[, 1:5] + 10
  refit <- sglssnal(shifted, d$b, d$group, nlambda = 5, stoptol = 1e-10)
  expect_equal(refit$lambda, fit$lambda)
  expect_equal(as.matrix(refit$x), as.matrix(fit$x), tolerance = 1e-6)
})

test_that("the returned objective and dual variables are in the documented units", {
  d <- scale_data(30, 50)
  fit <- sglssnal(
    d$A, d$b, d$group, nlambda = 4, alpha = 0.3, standardize = FALSE, stoptol = 1e-10
  )
  x <- as.matrix(fit$x)
  residual <- d$b - as.matrix(predict(fit, d$A))
  norms <- sqrt(rowsum(x^2, d$group))
  penalty <- fit$lambda * (0.3 * colSums(abs(x)) + 0.7 * sqrt(5) * colSums(norms))
  expect_equal(unname(fit$obj[1, ]), unname(colSums(residual^2) / 60 + penalty))
  expect_equal(fit$y, unname(-residual / 30), tolerance = 1e-5)
  expect_equal(fit$z, unname(-crossprod(d$A, fit$y)), tolerance = 1e-5)
})

test_that("column_sd() agrees with a direct computation", {
  A <- cbind(c(0, 0, 3, 5), 1e6 + 1:4, 7, 0)
  sd_n <- function(a) sqrt(mean((a - mean(a))^2))
  expected <- c(sd_n(A[, 1]), sd_n(1:4), 7, 1)
  expect_equal(column_sd(A), expected)
  expect_equal(column_sd(Matrix::Matrix(A, sparse = TRUE)), expected)
})
