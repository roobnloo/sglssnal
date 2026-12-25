test_that("compute_lip agrees between dense and sparse representations", {
  set.seed(1)
  n <- 50
  p <- 30
  A_dense <- matrix(rnorm(n * p), n, p)
  A_sparse <- Matrix::Matrix(A_dense, sparse = TRUE)

  lip_dense <- sglssnal:::compute_lip(A_dense)
  lip_sparse <- sglssnal:::compute_lip(A_sparse)

  expect_equal(lip_dense, lip_sparse, tolerance = 1e-8)
})

test_that("compute_lip matches a direct eigen() computation", {
  set.seed(2)
  n <- 20
  p <- 15
  A <- matrix(rnorm(n * p), n, p)

  lip <- sglssnal:::compute_lip(A)
  expected <- max(eigen(tcrossprod(A), symmetric = TRUE, only.values = TRUE)$values)

  expect_equal(as.numeric(lip), expected, tolerance = 1e-8)
})

test_that("compute_lip(center = TRUE) matches an explicitly centered A", {
  set.seed(3)
  A <- matrix(rnorm(20 * 15), 20, 15) + 3
  expected <- sglssnal:::compute_lip(sweep(A, 2, colMeans(A)))

  expect_equal(sglssnal:::compute_lip(A, center = TRUE), expected, tolerance = 1e-8)
  expect_equal(
    sglssnal:::compute_lip(Matrix::Matrix(A, sparse = TRUE), center = TRUE),
    expected,
    tolerance = 1e-8
  )
})

test_that("compute_lip agrees with svd() for tall, wide and very narrow A", {
  set.seed(4)
  for (dims in list(c(40, 8), c(8, 40), c(20, 2), c(20, 1))) {
    A <- matrix(rnorm(prod(dims)), dims[1], dims[2])
    expected <- svd(A, nu = 0, nv = 0)$d[1]^2
    expect_equal(sglssnal:::compute_lip(A), expected, tolerance = 1e-8)
  }
})

test_that("compute_lip handles a rank-one A", {
  # RSpectra fails on only some rank-one inputs, so try many.
  for (seed in 1:100) {
    set.seed(seed)
    a <- rnorm(20) * rbinom(20, 1, 0.5)
    for (A in list(matrix(a), outer(a, c(1, -2, 0.5)))) {
      A_sparse <- Matrix::Matrix(A, sparse = TRUE)
      expected <- sum(A^2)
      expected_centered <- sum(sweep(A, 2, colMeans(A))^2)
      expect_equal(sglssnal:::compute_lip(A), expected)
      expect_equal(sglssnal:::compute_lip(A_sparse), expected)
      expect_equal(
        sglssnal:::compute_lip(A_sparse, center = TRUE), expected_centered
      )
    }
  }
})

test_that("a sparse single-column A gives the same fit as a dense one", {
  for (seed in 1:20) {
    set.seed(seed)
    A <- matrix(rnorm(20) * rbinom(20, 1, 0.5))
    b <- 2 * A[, 1] + rnorm(20) + 1
    for (intercept in c(FALSE, TRUE)) {
      fit <- function(A) {
        sglssnal(A, b, group = 1, lambda = c(2, 0.5), intercept = intercept,
          standardize = FALSE, stoptol = 1e-10, verbose = 0L
        )
      }
      dense <- fit(A)
      sparse <- fit(Matrix::Matrix(A, sparse = TRUE))
      expect_equal(as.numeric(sparse$x), as.numeric(dense$x), tolerance = 1e-6)
      expect_equal(sparse$x0, dense$x0, tolerance = 1e-6)
    }
  }
})
