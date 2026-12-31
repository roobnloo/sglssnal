tall_problem <- function(n = 200, p = 30) {
  A <- matrix(rnorm(n * p), n, p) + rep(runif(p, -3, 3), each = n)
  colnames(A) <- paste0("var", seq_len(p))
  list(
    A = A,
    b = as.numeric(A[, 1:5] %*% rnorm(5) + rnorm(n)) + 4,
    group = rep(1:6, each = 5)
  )
}

test_that("compress_rows() keeps every inner product and maps y back", {
  set.seed(1)
  A <- matrix(rnorm(60 * 5), 60)
  b <- rnorm(60)
  y <- rnorm(60)

  small <- compress_rows(A, b, y)
  expect_equal(dim(small$A), c(7, 5))
  expect_equal(
    crossprod(cbind(small$A, small$b, small$y)),
    crossprod(cbind(A, b, y, deparse.level = 0))
  )
  expect_equal(small$expand(cbind(small$b, small$y)), cbind(b, y, deparse.level = 0))

  no_start <- compress_rows(A, b, numeric(60))
  expect_equal(dim(no_start$A), c(6, 5))
  expect_equal(no_start$y, numeric(6))
})

test_that("a compressed fit takes the same steps as an uncompressed one", {
  set.seed(2)
  d <- tall_problem()
  expect_true(should_compress(200, 30, 10))

  # The duplicated column makes A rank deficient.
  d$A[, 7] <- d$A[, 6]
  y0 <- rnorm(200)
  start <- list(y0 = y0, z0 = numeric(30), x0 = numeric(30))
  for (intercept in c(TRUE, FALSE)) {
    for (extra in list(list(), start)) {
      fit <- function() {
        do.call(sglssnal, c(d, extra, list(
          nlambda = 10, lambda_min_ratio = 0.01, alpha = 0.5,
          intercept = intercept, verbose = 0
        )))
      }
      compressed <- fit()
      plain <- with_mocked_bindings(fit(), should_compress = function(...) FALSE)

      for (part in c("lambda", "x", "x0", "y", "z", "obj")) {
        expect_equal(compressed[[part]], plain[[part]], tolerance = 1e-7)
      }
      info <- function(fit, name) sapply(fit$info, `[[`, name)
      expect_equal(info(compressed, "iter"), info(plain, "iter"))
      expect_equal(info(compressed, "mse"), info(plain, "mse"), tolerance = 1e-7)
    }
  }
})
