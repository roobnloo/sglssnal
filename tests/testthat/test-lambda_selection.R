selection_data <- function() {
  set.seed(7)
  A <- matrix(rnorm(60 * 20, mean = 1), 60, 20)
  b <- as.numeric(3 + A[, 1:5] %*% c(2, -1, 1, 0.5, 1) + rnorm(60, sd = 2))
  list(A = A, b = b, group = rep(1:4, each = 5))
}

test_that("without s, coef() and predict() return every lambda", {
  d <- selection_data()
  fit <- sglssnal(d$A, d$b, d$group, nlambda = 5)
  expect_equal(dim(coef(fit)), c(21, 5))
  expect_identical(coef(fit, s = NULL), coef(fit))
  expect_equal(as.matrix(coef(fit)[-1, ]), as.matrix(fit$x), ignore_attr = TRUE)
  expect_equal(dim(predict(fit, d$A)), c(60, 5))
})

test_that("a numeric s on the path gives the fitted solution, in the order asked", {
  d <- selection_data()
  fit <- sglssnal(d$A, d$b, d$group, nlambda = 6)
  ids <- c(4, 1, 6, 4)
  expect_identical(
    unname(as.matrix(coef(fit, s = fit$lambda[ids]))),
    unname(as.matrix(coef(fit)[, ids]))
  )
  expect_equal(
    unname(as.matrix(predict(fit, d$A, s = fit$lambda[ids]))),
    unname(as.matrix(predict(fit, d$A)[, ids]))
  )
})

test_that("a numeric s between fitted lambdas interpolates linearly", {
  d <- selection_data()
  fit <- sglssnal(d$A, d$b, d$group, lambda = c(0.5, 0.3, 0.1))
  full <- as.matrix(coef(fit))
  expect_true(any(full[-1, 1] != 0))
  # 0.35 is a quarter of the way from 0.3 to 0.5; 0.3 itself must stay exact.
  out <- as.matrix(coef(fit, s = c(0.35, 0.3, 0.2)))
  expect_equal(unname(out[, 1]), unname(0.25 * full[, 1] + 0.75 * full[, 2]))
  expect_identical(unname(out[, 2]), unname(full[, 2]))
  expect_equal(unname(out[, 3]), unname(0.5 * full[, 2] + 0.5 * full[, 3]))
  expect_equal(colnames(out), c("s=0.35", "s=0.3", "s=0.2"))

  expect_equal(
    unname(as.matrix(predict(fit, d$A, s = c(0.35, 0.3, 0.2)))),
    unname(cbind(1, d$A) %*% out)
  )
})

test_that("interpolation approaches the solution as the path gets finer", {
  d <- selection_data()
  exact <- coef(sglssnal(d$A, d$b, d$group, lambda = 0.3, stoptol = 1e-9))
  error <- function(gap) {
    fit <- sglssnal(d$A, d$b, d$group, lambda = 0.3 + c(gap, -gap), stoptol = 1e-9)
    max(abs(coef(fit, s = 0.3) - exact))
  }
  expect_gt(error(0.15), 1e-4)
  expect_lt(error(0.01), error(0.15) / 50)
})

test_that("s works with repeated lambdas, a single lambda, and no intercept", {
  d <- selection_data()
  fit <- sglssnal(d$A, d$b, d$group, lambda = c(0.6, 0.4, 0.4, 0.2), intercept = FALSE)
  expect_true(all(is.finite(as.matrix(coef(fit, s = c(0.5, 0.4, 0.3))))))
  expect_equal(
    unname(as.matrix(predict(fit, d$A, s = 0.5))),
    unname(d$A %*% as.matrix(coef(fit, s = 0.5))[-1, , drop = FALSE])
  )
  one <- sglssnal(d$A, d$b, d$group, lambda = 0.5)
  expect_identical(unname(as.matrix(coef(one, s = 0.5))), unname(as.matrix(coef(one))))
})

test_that("s outside the path gives the nearest end, with a warning if inexact", {
  d <- selection_data()
  fit <- sglssnal(d$A, d$b, d$group, lambda = c(0.5, 0.2))
  expect_warning(low <- coef(fit, s = 0.1), "outside the fitted path")
  expect_equal(as.numeric(low), as.numeric(coef(fit)[, 2]))
  expect_warning(high <- coef(fit, s = 0.6), "outside the fitted path")
  expect_equal(as.numeric(high), as.numeric(coef(fit)[, 1]))

  # The automatic path starts at an all-zero solution, which holds above it.
  auto <- sglssnal(d$A, d$b, d$group, nlambda = 5)
  expect_no_warning(zero <- coef(auto, s = 2 * auto$lambda[1]))
  expect_equal(as.numeric(zero), c(mean(d$b), rep(0, 20)))
})

test_that("lambda.min and lambda.1se select from a cross-validated fit", {
  d <- selection_data()
  cvfit <- cv.sglssnal(d$A, d$b, d$group, nlambda = 20, nfolds = 5)
  cv <- cvfit$cv_info
  ids <- c(cv$cv_lambda_id, cv$cv_lambda_1se_id)
  expect_lt(ids[2], ids[1])
  expect_lte(cv$cvm[ids[2]], cv$cvm[ids[1]] + cv$cvsd[ids[1]])
  expect_true(all(
    cv$cvm[seq_len(ids[2] - 1)] > cv$cvm[ids[1]] + cv$cvsd[ids[1]]
  ))

  both <- c("lambda.min", "lambda.1se")
  out <- coef(cvfit, s = both)
  expect_equal(colnames(out), both)
  expect_identical(unname(as.matrix(out)), unname(as.matrix(coef(cvfit)[, ids])))
  expect_equal(
    as.numeric(predict(cvfit, d$A, s = "lambda.1se")),
    as.numeric(predict(cvfit, d$A)[, ids[2]])
  )
  expect_equal(unname(summary(cvfit)$selected), ids)
})

test_that("cv standard errors match a direct computation with unequal folds", {
  d <- selection_data()
  foldid <- rep(1:3, times = c(10L, 20L, 30L))
  lambda <- c(20, 5, 1)
  cv <- cv.sglssnal(d$A, d$b, d$group, lambda = lambda, foldid = foldid)$cv_info

  mse <- sapply(1:3, function(t) {
    train <- foldid != t
    fit <- sglssnal(d$A[train, ], d$b[train], d$group,
      lambda = lambda, alpha = 0.05, stoptol = 1e-4
    )
    colMeans(as.matrix(d$b[!train] - predict(fit, d$A[!train, ]))^2)
  })
  w <- c(10, 20, 30) / 60
  mean_error <- as.numeric(mse %*% w)
  se <- sqrt(as.numeric((mse - mean_error)^2 %*% w) / 2)
  expect_equal(cv$cvm, 60 * mean_error)
  expect_equal(cv$cvsd, 60 * se)
})

test_that("an unusable s is rejected with an informative error", {
  d <- selection_data()
  fit <- sglssnal(d$A, d$b, d$group, lambda = c(10, 2))
  expect_error(coef(fit, s = "lambda.min"), "needs a cross-validated fit")
  expect_error(coef(fit, s = "lambda.max"), "must be \"lambda.min\" or \"lambda.1se\"")
  expect_error(coef(fit, s = -1), "nonnegative numbers")
  expect_error(predict(fit, d$A, s = NA_real_), "nonnegative numbers")
  expect_error(coef(fit, s = numeric(0)), "nonnegative numbers")

  old <- cv.sglssnal(d$A, d$b, d$group, lambda = c(10, 2), nfolds = 3)
  old$cv_info[c("cvsd", "cv_lambda_1se_id")] <- NULL
  expect_error(coef(old, s = "lambda.1se"), "older version")
  expect_equal(dim(coef(old, s = "lambda.min")), c(21, 1))
  expect_output(print(old), "lambda.min")
})

test_that("cv.sglssnal() and predict() accept a matrix of class AsIs", {
  d <- selection_data()
  plain <- cv.sglssnal(d$A, d$b, d$group, lambda = c(5, 2), nfolds = 3)
  as_is <- cv.sglssnal(I(d$A), d$b, d$group, lambda = c(5, 2), nfolds = 3)
  expect_equal(as_is$cv_info, plain$cv_info)
  expect_equal(predict(as_is, I(d$A)), predict(plain, d$A))
})
