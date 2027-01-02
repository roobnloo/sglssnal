# Divergence of the fitted values with respect to b, by central differences.
measured_df <- function(A, b, group, lambda, ..., h = 1e-4) {
  fitted_values <- function(b) {
    fit <- sglssnal(A, b, group, lambda = lambda, stoptol = 1e-11, ...)
    as.matrix(predict(fit, A))
  }
  rowSums(vapply(seq_along(b), function(i) {
    step <- replace(numeric(length(b)), i, h)
    (fitted_values(b + step)[i, ] - fitted_values(b - step)[i, ]) / (2 * h)
  }, numeric(length(lambda))))
}

df_data <- function(n, p, sparse = FALSE) {
  set.seed(1)
  A <- matrix(rnorm(n * p, mean = 0.5), n, p)
  if (sparse) {
    A[runif(n * p) < 0.7] <- 0
    A <- Matrix::Matrix(A, sparse = TRUE)
  }
  b <- as.numeric(A[, 1:8] %*% rnorm(8) + rnorm(n))
  list(A = A, b = b, group = rep(seq_len(p / 5), each = 5))
}

expect_df_measured <- function(d, lambda, ...) {
  fit <- sglssnal(d$A, d$b, d$group, lambda = lambda, stoptol = 1e-11, ...)
  # Otherwise the case would not test much.
  expect_gt(max(summary(fit)$path$nonzero), 5)
  expect_equal(
    summary(fit, A = d$A)$path$df,
    unname(measured_df(d$A, d$b, d$group, lambda, ...)),
    tolerance = 1e-4
  )
}

test_that("df matches the measured sensitivity of the fitted values", {
  for (sparse in c(FALSE, TRUE)) {
    tall <- df_data(40, 15, sparse)
    expect_df_measured(tall, c(1e4, 0.3, 0.05))
    expect_df_measured(tall, c(0.125, 0.025), standardize = FALSE, intercept = FALSE)
    # More active columns than rows
    wide <- df_data(20, 40, sparse)
    expect_df_measured(wide, c(0.2, 0.02), alpha = 0)
  }
})

test_that("df covers the lasso, unpenalized groups and single-column groups", {
  d <- df_data(40, 15)
  expect_df_measured(d, c(0.15, 0.05), alpha = 1)
  expect_df_measured(d, c(0.15, 0.05), pfgroup = c(0, 1, 2))
  d$group <- c(3, 3, 1, 2, 2, 2, 7, 1, 1, 7, 7, 4, 4, 4, 4)
  expect_df_measured(d, c(0.15, 0.05))
  d$group <- 1:15
  expect_df_measured(d, c(0.15, 0.05))
})

test_that("df of a lasso fit is its number of nonzeros, plus the intercept", {
  d <- df_data(40, 15)
  path <- summary(sglssnal(d$A, d$b, d$group, nlambda = 5, alpha = 1), A = d$A)$path
  expect_equal(path$df, path$nonzero + 1)
})

test_that("aic and bic agree with stats::extractAIC() for an unpenalized fit", {
  d <- df_data(40, 15)
  fit <- sglssnal(d$A, d$b, d$group, lambda = 1e-7, stoptol = 1e-10)
  path <- summary(fit, A = d$A)$path
  least_squares <- lm(d$b ~ d$A)
  expect_equal(path$aic, extractAIC(least_squares)[2], tolerance = 1e-5)
  expect_equal(path$bic, extractAIC(least_squares, k = log(40))[2], tolerance = 1e-5)
})

test_that("summary() adds df only when given the matching A", {
  d <- df_data(40, 15)
  cvfit <- cv.sglssnal(d$A, d$b, d$group, nlambda = 4, nfolds = 3)
  expect_null(summary(cvfit)$path$df)
  expect_length(summary(cvfit, A = d$A)$path$df, 4)
  expect_output(print(summary(cvfit, A = d$A)), "groups +df +aic +bic")
  expect_error(summary(cvfit, A = d$A[-1, ]), "must have the dimensions")
})

test_that("df works on the riboflavin data, whose matrix has an extra class", {
  fit <- sglssnal(
    riboflavin$A, riboflavin$b, riboflavin$group,
    nlambda = 5, lambda_min_ratio = 0.1, alpha = 0.5
  )
  path <- summary(fit, A = riboflavin$A)$path
  expect_equal(path$df[1], 1)
  expect_true(all(path$df <= pmin(path$nonzero + 1, 71) + 1e-8))
  expect_gt(path$df[5], 2)
})
