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
