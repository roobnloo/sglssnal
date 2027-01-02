lambda_path_data <- function(n, p, sparse = FALSE) {
  set.seed(1)
  A <- matrix(rnorm(n * p, mean = 0.5), n, p)
  if (sparse) {
    A[runif(n * p) < 0.7] <- 0
    A <- Matrix::Matrix(A, sparse = TRUE)
  }
  b <- as.numeric(A[, 1:5] %*% rnorm(5) + rnorm(n))
  list(A = A, b = b, group = rep(seq_len(p / 5), times = 5))
}

test_that("the automatic path starts at the smallest lambda with an empty model", {
  nonzeros_near_start <- function(d, ...) {
    at_start <- sglssnal(d$A, d$b, d$group, nlambda = 1, ...)
    below <- sglssnal(
      d$A, d$b, d$group, lambda = 0.99 * at_start$lambda, stoptol = 1e-10, ...
    )
    c(sum(at_start$x != 0), sum(below$x != 0))
  }
  for (sparse in c(FALSE, TRUE)) {
    d <- lambda_path_data(30, 40, sparse)
    for (alpha in c(0, 0.05, 0.5, 1)) {
      for (intercept in c(TRUE, FALSE)) {
        nonzeros <- nonzeros_near_start(d, alpha = alpha, intercept = intercept)
        expect_equal(nonzeros[1], 0)
        expect_gt(nonzeros[2], 0)
      }
    }
    nonzeros <- nonzeros_near_start(d, pfgroup = c(0, 3, 1:6), standardize = FALSE)
    expect_equal(nonzeros[1], 0)
    expect_gt(nonzeros[2], 0)
  }
})

test_that("lambda_max() has the known value for the lasso and the group lasso", {
  Atb <- c(3, -4, 1, 0, 0)
  group <- c("b", "b", "a", "a", "c")
  expect_equal(lambda_max(Atb, group, alpha = 1, pfgroup = c(1, 1, 1)), 4)
  expect_equal(lambda_max(Atb, group, alpha = 0, pfgroup = c(1, 2, 1)), 2.5)
  # A group without any penalty is ignored
  expect_equal(lambda_max(Atb, group, alpha = 0, pfgroup = c(1, 0, 1)), 1)
  expect_equal(lambda_max(numeric(5), group, alpha = 0.5, pfgroup = c(1, 1, 1)), 0)
})

test_that("the default path ends sooner when A has fewer rows than columns", {
  end <- function(fit) min(fit$lambda) / max(fit$lambda)
  wide <- lambda_path_data(20, 40)
  tall <- lambda_path_data(40, 20)
  expect_equal(end(sglssnal(wide$A, wide$b, wide$group, nlambda = 5)), 0.01)
  expect_equal(end(sglssnal(tall$A, tall$b, tall$group, nlambda = 5)), 1e-4)
  expect_equal(end(cv.sglssnal(wide$A, wide$b, wide$group, nlambda = 5, nfolds = 3)), 0.01)
})
