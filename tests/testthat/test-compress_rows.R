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
  expect_equal(small$expand(cbind(small$b, small$y), NULL), cbind(b, y, deparse.level = 0))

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

test_that("compress_rows_sparse() keeps every inner product and maps y back", {
  set.seed(3)
  n <- 80
  A <- Matrix::rsparsematrix(n, 6, 0.3)
  A <- cbind(
    A,
    A[, 1] + A[, 2], # rank deficient
    1e5 + rnorm(n), # no zeros, and a mean far above its spread
    1e-6 * A[, 3]^2 # badly scaled
  )
  b <- rnorm(n)
  y <- rnorm(n)
  for (center in c(TRUE, FALSE)) {
    if (center) {
      b <- b - mean(b)
      y <- y - mean(y)
    }
    plain <- as.matrix(A)
    if (center) plain <- scale(plain, scale = FALSE)
    all <- cbind(plain, b, y, deparse.level = 0)
    unit <- function(X) X / rep(sqrt(colSums(all^2)), each = nrow(X))

    small <- compress_rows_sparse(A, b, y, center)
    expect_equal(
      crossprod(unit(cbind(small$A, small$b, small$y))),
      crossprod(unit(all)),
      tolerance = 1e-10
    )
    expect_equal(small$A_mean, if (center) unname(Matrix::colMeans(A)) else numeric(9))
    X <- matrix(rnorm(18), 9)
    X[8, ] <- 0
    expect_equal(
      small$expand(cbind(small$b, small$y), X),
      cbind(b, y, deparse.level = 0),
      tolerance = 1e-6
    )
    expect_equal(nrow(compress_rows_sparse(A, b, numeric(n), center)$A), 9)
  }
})

test_that("a compressed sparse fit takes the same steps as an uncompressed one", {
  set.seed(4)
  n <- 400
  p <- 30
  A <- Matrix::rsparsematrix(n, p, 0.2, rand.x = function(k) 1 + rpois(k, 2))
  A[, 7] <- A[, 6]
  A[, 8] <- 1
  A[, 9] <- 0
  A[, 10] <- 100 + rnorm(n)
  colnames(A) <- paste0("var", seq_len(p))
  b <- as.numeric(A[, 1:5] %*% rnorm(5) + rnorm(n)) + 4
  expect_true(should_compress_sparse(n, p, Matrix::nnzero(A), 10))

  start <- list(y0 = rnorm(n), z0 = numeric(p), x0 = numeric(p))
  for (intercept in c(TRUE, FALSE)) {
    for (standardize in c(TRUE, FALSE)) {
      for (extra in list(list(), start)) {
        fit <- function() {
          do.call(sglssnal, c(extra, list(
            A = A, b = b, group = rep(1:6, each = 5), nlambda = 10,
            lambda_min_ratio = 0.01, alpha = 0.5, intercept = intercept,
            standardize = standardize, stoptol = 1e-9, verbose = 0
          )))
        }
        compressed <- fit()
        plain <- with_mocked_bindings(
          fit(),
          should_compress_sparse = function(...) FALSE
        )
        for (part in c("lambda", "x", "x0", "y", "z", "obj")) {
          expect_equal(compressed[[part]], plain[[part]], tolerance = 1e-6)
        }
        mse <- function(fit) sapply(fit$info, `[[`, "mse")
        expect_equal(mse(compressed), mse(plain), tolerance = 1e-6)
      }
    }
  }
})

test_that("a sparse A is compressed only when that makes products cheaper", {
  expect_true(should_compress_sparse(1e4, 100, 1e5, 1))
  expect_false(should_compress_sparse(1e4, 100, 9999, 50))
  expect_false(should_compress_sparse(150, 100, 15000, 50))
  # Full rows make the Gram matrix expensive, which one lambda does not repay.
  expect_false(should_compress_sparse(1e4, 500, 1e6, 1))
  expect_true(should_compress_sparse(1e4, 500, 1e6, 50))
  # p^2 overflows an integer here
  expect_false(should_compress_sparse(200000L, 50000L, 1e6, 50))
})
