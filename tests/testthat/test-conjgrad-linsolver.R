test_that("pcg (solver 3) matches direct dense solve (solver 1) - sparse A", {
  set.seed(1)
  n <- 150
  p <- 40
  A <- matrix(rnorm(n * p), nrow = n)
  A_sp <- Matrix::Matrix(A, sparse = TRUE)
  rhs <- rnorm(n)
  u <- rnorm(p)
  group <- rep(1:4, each = 10)
  gs_list <- sglssnal:::group_structure(p, group, rep(1, 4))
  lam1 <- 0.1
  lam2 <- 0.2
  sig <- 1.0
  par <- list(tol = 1e-10, maxit = 5000, precond = 0)

  # density = 0L keeps n <= 1000 routed to solver 1 (dense direct, ground
  # truth); density = 9000L forces solver 3 via the (n > 100 && density >
  # 8000) branch regardless of the true active-set size.
  r1 <- sglssnal:::conjgrad_linsolver_interface(
    A_sp, rhs, u, lam1, lam2, gs_list, density = 0L, sig = sig, par = par
  )
  r3 <- sglssnal:::conjgrad_linsolver_interface(
    A_sp, rhs, u, lam1, lam2, gs_list, density = 9000L, sig = sig, par = par
  )

  expect_equal(as.numeric(r1$dy), as.numeric(r3$dy), tolerance = 1e-8)
  expect_equal(r1$solve_ok, 1L)
  expect_equal(r3$solve_ok, 1L)
  expect_true(length(r3$resnrm) > 1) # confirms psqmr actually iterated
})

test_that("pcg (solver 3) matches direct dense solve (solver 1) - dense A", {
  set.seed(2)
  n <- 150
  p <- 40
  A <- matrix(rnorm(n * p), nrow = n)
  rhs <- rnorm(n)
  u <- rnorm(p)
  group <- rep(1:4, each = 10)
  gs_list <- sglssnal:::group_structure(p, group, rep(1, 4))
  lam1 <- 0.1
  lam2 <- 0.2
  sig <- 1.0
  par <- list(tol = 1e-10, maxit = 5000, precond = 0)

  r1 <- sglssnal:::conjgrad_linsolver_interface_dense(
    A, rhs, u, lam1, lam2, gs_list, density = 0L, sig = sig, par = par
  )
  r3 <- sglssnal:::conjgrad_linsolver_interface_dense(
    A, rhs, u, lam1, lam2, gs_list, density = 9000L, sig = sig, par = par
  )

  expect_equal(as.numeric(r1$dy), as.numeric(r3$dy), tolerance = 1e-8)
  expect_true(length(r3$resnrm) > 1)
})

test_that("Woodbury solvers (2 and 3) match solver 1 for sparse and dense A", {
  set.seed(4)
  n <- 150
  p <- 40
  A_sp <- Matrix::rsparsematrix(n, p, density = 0.2)
  A <- as.matrix(A_sp)
  rhs <- rnorm(n)
  u <- rnorm(p)
  group <- rep(1:4, each = 10)
  gs_list <- sglssnal:::group_structure(p, group, rep(1, 4))
  par <- list(tol = 1e-10, maxit = 5000, precond = 0)

  # density only drives the dispatch here: n + 1 selects solver 1, 0 selects
  # solver 2, 9000 solver 3.
  solve_with <- function(interface, A, density) {
    r <- interface(
      A, rhs, u, 0.1, 0.2, gs_list, density = density, sig = 1, par = par
    )
    as.numeric(r$dy)
  }
  sparse <- sglssnal:::conjgrad_linsolver_interface
  dense <- sglssnal:::conjgrad_linsolver_interface_dense
  truth <- solve_with(dense, A, n + 1L)

  expect_gt(max(abs(truth - rhs)), 1e-3) # not the trivial identity case
  expect_equal(solve_with(sparse, A_sp, 0L), truth, tolerance = 1e-8)
  expect_equal(solve_with(sparse, A_sp, 9000L), truth, tolerance = 1e-8)
  expect_equal(solve_with(dense, A, 0L), truth, tolerance = 1e-8)
  expect_equal(solve_with(dense, A, 9000L), truth, tolerance = 1e-8)
})

test_that("solver 3 handles the no-active-groups (identity) case", {
  set.seed(3)
  n <- 150
  p <- 40
  A <- Matrix::Matrix(matrix(rnorm(n * p), nrow = n), sparse = TRUE)
  rhs <- rnorm(n)
  u <- rep(0.01, p) # small enough that proximal_l1(u, lam1) is all zero
  group <- rep(1:4, each = 10)
  gs_list <- sglssnal:::group_structure(p, group, rep(1, 4))
  lam1 <- 0.1
  lam2 <- 0.2
  sig <- 1.0
  par <- list(tol = 1e-10, maxit = 5000, precond = 0)

  r3 <- sglssnal:::conjgrad_linsolver_interface(
    A, rhs, u, lam1, lam2, gs_list, density = 9000L, sig = sig, par = par
  )

  expect_equal(as.numeric(r3$dy), rhs)
  expect_equal(r3$solve_ok, 1L)
  expect_equal(length(r3$resnrm), 1L)
})

test_that("center = TRUE matches solving with an explicitly centered A", {
  set.seed(4)
  n <- 150
  p <- 40
  A <- matrix(rnorm(n * p), nrow = n) + 3
  A_centered <- sweep(A, 2, colMeans(A))
  rhs <- rnorm(n)
  rhs <- rhs - mean(rhs)
  u <- rnorm(p)
  gs_list <- sglssnal:::group_structure(p, rep(1:4, each = 10), rep(1, 4))
  par <- list(tol = 1e-10, maxit = 5000, precond = 0)

  # n = 150 routes density 200 to solver 1, 40 to solver 2, 9000 to solver 3
  for (density in c(200L, 40L, 9000L)) {
    expected <- sglssnal:::conjgrad_linsolver_interface_dense(
      A_centered, rhs, u, 0.1, 0.2, gs_list, density, 1, par
    )$dy
    dense <- sglssnal:::conjgrad_linsolver_interface_dense(
      A, rhs, u, 0.1, 0.2, gs_list, density, 1, par, center = TRUE
    )$dy
    sparse <- sglssnal:::conjgrad_linsolver_interface(
      Matrix::Matrix(A, sparse = TRUE), rhs, u, 0.1, 0.2, gs_list, density, 1,
      par, center = TRUE
    )$dy
    expect_equal(dense, expected, tolerance = 1e-8)
    expect_equal(sparse, expected, tolerance = 1e-8)
  }
})

test_that("every solver matches a Newton matrix built directly from its definition", {
  set.seed(5)
  n <- 150
  p <- 40
  # Unequal, interleaved groups: the columns of a group are not contiguous.
  group <- rep(c(3, 1, 2, 1, 4, 3, 3, 1), length.out = p)
  pfgroup <- c(1, 2, 0.5, 10) # the last group is shrunk to zero
  gs_list <- sglssnal:::group_structure(p, group, pfgroup)
  A_sp <- Matrix::rsparsematrix(n, p, density = 0.2)
  A <- as.matrix(A_sp)
  rhs <- rnorm(n)
  u <- rnorm(p)
  lam1 <- 0.3
  lam2 <- 0.4
  sig <- 1.7
  par <- list(tol = 1e-12, maxit = 5000, precond = 0)

  # I + sig * A J A', where J is the Jacobian of the prox at u.
  v <- sign(u) * pmax(abs(u) - lam1, 0)
  newton <- diag(n)
  num_active <- 0
  for (g in 1:4) {
    idx <- which(group == g & v != 0)
    grp_norm <- sqrt(sum(v[idx]^2))
    weight <- lam2 * pfgroup[g]
    if (grp_norm > weight) {
      num_active <- num_active + 1
      jac <- (1 - weight / grp_norm) * diag(length(idx)) +
        weight / grp_norm^3 * tcrossprod(v[idx])
      newton <- newton + sig * A[, idx] %*% jac %*% t(A[, idx])
    }
  }
  expect_equal(num_active, 3)
  expected <- solve(newton, rhs)

  # density n + 1 selects solver 1, 0 solver 2 and 9000 solver 3.
  for (density in c(n + 1L, 0L, 9000L)) {
    dense <- sglssnal:::conjgrad_linsolver_interface_dense(
      A, rhs, u, lam1, lam2, gs_list, density, sig, par
    )$dy
    sparse <- sglssnal:::conjgrad_linsolver_interface(
      A_sp, rhs, u, lam1, lam2, gs_list, density, sig, par
    )$dy
    expect_equal(as.numeric(dense), expected, tolerance = 1e-8)
    expect_equal(as.numeric(sparse), expected, tolerance = 1e-8)
  }
})

test_that("solver 2 iterates for a sparse A only when that beats factorizing", {
  set.seed(6)
  n <- 400
  p <- 300
  A <- Matrix::rsparsematrix(n, p, density = 0.02)
  group <- rep(1:30, each = 10)
  gs_list <- sglssnal:::group_structure(p, group, rep(1, 30))
  rhs <- rnorm(n)
  rhs <- rhs - mean(rhs)
  u <- rnorm(p)
  par <- list(tol = 1e-9, maxit = 500, precond = 0)

  # A large sig makes the system too ill-conditioned for a short run of
  # iterations, so the solver must fall back on the factorization.
  for (sig in c(0.1, 1e6)) {
    for (center in c(TRUE, FALSE)) {
      fit <- function(density) {
        sglssnal:::conjgrad_linsolver_interface(
          A, rhs, u, 0.1, 0.2, gs_list, density, sig, par, center = center
        )
      }
      reduced <- fit(0L)
      direct <- fit(n + 1L)
      expect_equal(length(reduced$resnrm) > 1, sig == 0.1)
      expect_equal(reduced$solve_ok, 1L)
      expect_equal(reduced$dy, direct$dy, tolerance = 1e-6)
    }
  }
})

test_that("the direct solver handles a banded Newton system", {
  # Each column overlaps only its neighbors, so the reduced system is banded.
  # Armadillo's solver for banded matrices reads both triangles, of which only
  # the lower one is filled in.
  set.seed(7)
  n <- 400
  p <- 200
  i <- outer(0:3, 2 * seq_len(p) - 1, "+")
  A_sp <- Matrix::sparseMatrix(
    i = pmin(as.vector(i), n), j = rep(seq_len(p), each = 4),
    x = rnorm(4 * p), dims = c(n, p)
  )
  A <- as.matrix(A_sp)
  group <- rep(1:40, each = 5)
  gs_list <- sglssnal:::group_structure(p, group, rep(1, 40))
  rhs <- rnorm(n)
  u <- rnorm(p)
  lam1 <- 0.1
  lam2 <- 0.2
  sig <- 1e6 # too ill-conditioned for the iterative solver to be tried for long
  par <- list(tol = 1e-9, maxit = 500, precond = 0)

  v <- sign(u) * pmax(abs(u) - lam1, 0)
  newton <- diag(n)
  for (g in unique(group)) {
    idx <- which(group == g & v != 0)
    grp_norm <- sqrt(sum(v[idx]^2))
    if (grp_norm > lam2) {
      jac <- (1 - lam2 / grp_norm) * diag(length(idx)) +
        lam2 / grp_norm^3 * tcrossprod(v[idx])
      newton <- newton + sig * A[, idx] %*% jac %*% t(A[, idx])
    }
  }
  expected <- solve(newton, rhs)

  # density 0 selects solver 2.
  dense <- sglssnal:::conjgrad_linsolver_interface_dense(
    A, rhs, u, lam1, lam2, gs_list, 0L, sig, par
  )
  sparse <- sglssnal:::conjgrad_linsolver_interface(
    A_sp, rhs, u, lam1, lam2, gs_list, 0L, sig, par
  )
  # Both were solved directly, without iterations.
  expect_length(dense$resnrm, 1)
  expect_length(sparse$resnrm, 1)
  expect_equal(as.numeric(dense$dy), expected, tolerance = 1e-6)
  expect_equal(as.numeric(sparse$dy), expected, tolerance = 1e-6)
})

test_that("iterations that converge at the cap count as converged", {
  set.seed(8)
  n <- 150
  p <- 40
  A <- matrix(rnorm(n * p), nrow = n)
  gs_list <- sglssnal:::group_structure(p, rep(1:4, each = 10), rep(1, 4))
  rhs <- rnorm(n)
  u <- rnorm(p)
  # density 9000 selects solver 3.
  solve_within <- function(maxit) {
    sglssnal:::conjgrad_linsolver_interface_dense(
      A, rhs, u, 0.1, 0.2, gs_list, 9000L, 1,
      list(tol = 1e-8, maxit = maxit, precond = 0)
    )
  }
  free <- solve_within(5000L)
  needed <- length(free$resnrm) - 1L
  expect_equal(free$solve_ok, 1L)
  expect_gt(needed, 2)

  at_cap <- solve_within(needed)
  expect_equal(at_cap$solve_ok, 1L)
  expect_equal(at_cap$dy, free$dy)
  expect_equal(solve_within(needed - 1L)$solve_ok, -2L)
})

test_that("large problems that no dispatch condition covers are solved iteratively", {
  set.seed(9)
  p <- 40
  gs_list <- sglssnal:::group_structure(p, rep(1:4, each = 10), rep(1, 4))
  u <- rnorm(p)
  par <- list(tol = 1e-10, maxit = 500, precond = 0)
  iterations <- function(n, density) {
    A <- matrix(rnorm(n * p), nrow = n)
    fit <- sglssnal:::conjgrad_linsolver_interface_dense(
      A, rnorm(n), u, 0.1, 0.2, gs_list, density, 1, par
    )
    expect_equal(fit$solve_ok, 1L)
    length(fit$resnrm) - 1L
  }

  # More than n nonzeros, but too few for the condition that selects solver 3.
  expect_gt(iterations(1001L, 1002L), 0)
  expect_gt(iterations(2001L, 5000L), 0)
  # Either side of that gap, a dense A is solved directly.
  expect_equal(iterations(1000L, 1001L), 0)
  expect_equal(iterations(1001L, 1001L), 0)
})
