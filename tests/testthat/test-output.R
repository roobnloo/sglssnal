output_data <- function() {
  set.seed(1)
  n <- 50
  p <- 20
  A <- matrix(rnorm(n * p), n, p)
  b <- as.numeric(A[, 1:5] %*% rnorm(5) + rnorm(n, sd = 0.1))
  list(A = A, b = b, group = rep(1:4, each = 5))
}

test_that("fits are silent by default", {
  d <- output_data()
  expect_silent(sglssnal(d$A, d$b, d$group, nlambda = 3))
  expect_silent(cv.sglssnal(d$A, d$b, d$group, nlambda = 3, nfolds = 3))
})

test_that("verbose = 1 shows a single progress bar", {
  d <- output_data()
  bars <- function(out) lengths(regmatches(out, gregexpr("100%", out)))
  out <- capture.output(fit <- sglssnal(d$A, d$b, d$group, nlambda = 3, verbose = 1))
  expect_equal(sum(bars(out)), 1)
  out <- capture.output(
    fit <- cv.sglssnal(d$A, d$b, d$group, nlambda = 3, nfolds = 3, verbose = 1)
  )
  expect_equal(sum(bars(out)), 1)
})

test_that("verbose = 2 prints one aligned row per lambda", {
  d <- output_data()
  expect_no_message(
    out <- capture.output(
      fit <- sglssnal(d$A, d$b, d$group, nlambda = 4, verbose = 2)
    )
  )
  expect_match(out[1], "n = 50, p = 20, groups = 4", fixed = TRUE)
  rows <- grep("converged$", out, value = TRUE)
  expect_length(rows, 4)
  expect_length(out, 6)
  expect_length(unique(nchar(rows)), 1)

  out <- capture.output(
    fit <- cv.sglssnal(d$A, d$b, d$group, nlambda = 4, nfolds = 3, verbose = 2)
  )
  expect_length(grep("converged$", out), 16)
  expect_equal(sum(out == "Full data"), 1)
  expect_length(grep("^Fold [123] of 3$", out), 3)
})

test_that("verbose = 3 prints the trace on the same stream, after a legend", {
  d <- output_data()
  for (A in list(d$A, Matrix::Matrix(d$A, sparse = TRUE))) {
    expect_no_message(
      out <- capture.output(
        fit <- sglssnal(A, d$b, d$group, lambda = c(1, 0.05), verbose = 3)
      )
    )
    expect_length(grep("^Outer rows", out), 1)
    expect_length(grep("^lambda [12] of 2", out), 2)
    iterations <- sapply(fit$info, `[[`, "iter")
    # One row per iteration, plus the starting point.
    expect_length(grep("^ {2,6}[0-9]+  [0-9.e+-]+  ", out), sum(iterations + 1))
    expect_length(grep("^  converged after", out), 2)
  }
})

test_that("lambdas that do not converge give one warning naming them", {
  d <- output_data()
  warnings <- capture_warnings(
    fit <- sglssnal(d$A, d$b, d$group, lambda = c(1e4, 0.1, 0.01), maxit = 2)
  )
  expect_length(warnings, 1)
  expect_match(warnings, "maxit = 2 iterations at 2 of 3 lambda values: 0.1, 0.01.", fixed = TRUE)
  expect_equal(summary(fit)$path$converged, c(TRUE, FALSE, FALSE))

  lambda <- 10^-(1:8)
  expect_warning(
    sglssnal(d$A, d$b, d$group, lambda = lambda, maxit = 1),
    "1e-05, ...", fixed = TRUE, class = "sglssnal_not_converged"
  )
})

test_that("cross-validation gives one warning for all its fits", {
  d <- output_data()
  warnings <- capture_warnings(
    cv.sglssnal(d$A, d$b, d$group, lambda = c(1e4, 0.1), nfolds = 3, maxit = 2)
  )
  expect_length(warnings, 1)
  expect_match(warnings, "1 of 2 on the full data and 3 of 6 across the folds", fixed = TRUE)
})

test_that("converging on the last allowed iteration counts as converged", {
  d <- output_data()
  iter <- sglssnal(d$A, d$b, d$group, lambda = 0.1)$info[[1]]$iter
  fit <- expect_no_warning(sglssnal(d$A, d$b, d$group, lambda = 0.1, maxit = iter))
  expect_equal(fit$info[[1]]$msg, "converged")
  expect_warning(
    sglssnal(d$A, d$b, d$group, lambda = 0.1, maxit = iter - 1),
    class = "sglssnal_not_converged"
  )
})

test_that("summary() counts nonzero coefficients and groups", {
  d <- output_data()
  group <- rep(c("b", "a", "d", "c"), 5)
  fit <- sglssnal(d$A, d$b, group, nlambda = 6, alpha = 0.5)
  s <- summary(fit)
  x <- as.matrix(fit$x)
  expect_equal(s$path$nonzero, unname(colSums(x != 0)))
  expect_equal(
    s$path$groups,
    unname(apply(x, 2, function(col) length(unique(group[col != 0]))))
  )
  expect_equal(s$path$nonzero[1], 0)
  expect_equal(sapply(fit$info, `[[`, "nnz"), s$path$nonzero)
  expect_equal(s$path$lambda, fit$lambda)
  expect_equal(c(s$n, s$p, s$ngroups), c(50, 20, 4))
})

test_that("print methods show the table and return their input invisibly", {
  d <- output_data()
  fit <- sglssnal(d$A, d$b, d$group, nlambda = 3)
  expect_output(out <- withVisible(print(fit)), "lambda nonzero groups iter converged")
  expect_identical(out, list(value = fit, visible = FALSE))
  expect_output(print(fit), "sglssnal(A = d$A", fixed = TRUE)
  expect_output(print(summary(fit)), "Converged at 3 of 3 lambda values")
  expect_output(
    print(sglssnal(d$A, d$b, d$group, lambda = 1)), "lambda nonzero"
  )

  cvfit <- cv.sglssnal(d$A, d$b, d$group, nlambda = 3, nfolds = 4)
  best <- cvfit$cv_info$cv_lambda_id
  expect_output(print(cvfit), "cv.sglssnal(A = d$A", fixed = TRUE)
  expect_output(print(cvfit), "4-fold cross-validation over 3 lambda values")
  expect_output(print(cvfit), "\nlambda.min .*\nlambda.1se ")
  expect_output(print(summary(cvfit)), "Selected by 4-fold cross-validation: lambda.min = ")
  expect_output(print(summary(cvfit)), paste0("(s", best - 1, "), lambda.1se"), fixed = TRUE)
  expect_equal(summary(cvfit)$path$cv_error, cvfit$cv_info$cvm)
  expect_equal(summary(cvfit)$path$cv_se, cvfit$cv_info$cvsd)
})

test_that("printing stays short when the call holds the data", {
  d <- output_data()
  fit <- do.call(sglssnal, list(d$A, d$b, d$group, lambda = 1))
  expect_lt(length(capture.output(print(fit))), 15)
})
