# sglssnal (development version)

## Breaking change: the scale of `lambda`

* The loss is now divided by the number of rows, `1/(2n) ||b - x0 - Ax||^2`, and
  `standardize = TRUE` now scales columns to unit variance instead of unit norm.
  `lambda` therefore means the same as in `glmnet`, and no longer depends on the
  number of rows. **Code that passes its own `lambda` must convert it**: divide it
  by `sqrt(nrow(A))`, or by `nrow(A)` with `standardize = FALSE`. With
  `standardize = TRUE` the conversion is exact only for columns with mean zero.
* Objective values and the dual variables `y` and `z` are on the new scale.
* With `standardize = TRUE`, adding a constant to a column of `A` no longer
  changes its coefficient. Previously a column with a mean far from zero was
  penalized more.
* `cv.sglssnal()` now applies the same penalty relative to the data in the folds as
  on all the data.

## Other changes

* With `intercept = TRUE` (the default), `sglssnal()` now returns the correct
  solution when the columns of `A` are not centered. Previously the solver
  ignored the intercept when computing its Newton steps, and could report
  convergence at a point that was not optimal.
* `sglssnal()` now stops with a clear error when `A` has nothing to fit: every
  entry is zero or, with an intercept, every column is constant. Previously such
  an `A` returned an all-zero fit if both `lambda` and `Lip` were supplied, and
  failed with an unclear message otherwise.
* The reported objective and `mse` now account for the intercept.
* `predict()` now uses each lambda's own intercept. Previously it failed when a
  fit with an intercept had more than one lambda.
* `sglssnal()` is faster, most of all for sparse `A` and for dense `A` with many
  active groups. Solutions are unchanged.
* `sglssnal()` is faster still for a dense `A` with many more rows than columns,
  which it now replaces by an equivalent problem with about as many rows as `A`
  has columns, and for a sparse `A`, where it now solves well-conditioned Newton
  systems iteratively.
* `sglssnal()` now uses the same replacement for a sparse `A` with many more rows
  than columns, when it has enough nonzero entries for that to be faster.
* `sglssnal()` is faster for a wide `A`: at each lambda it leaves out groups that
  a screening rule says are zero, and checks afterward that they are. It is also
  faster when many coefficients are nonzero, since it keeps the inner products of
  the columns of `A` from one step to the next. Solutions are the same to within
  `stoptol`.
* `cv.sglssnal()` is faster, and so is the preparation of a dense `A`.
* `sglssnal()` now converges for a `stoptol` close to the limit of double
  precision, such as `1e-13`, where it could get stuck until `maxit`.
* `sglssnal()` now works with more than 65,535 columns. Previously it stopped with
  "SpMat::init(): requested size is too large".
* `sglssnal()` no longer fails with "eigen decomposition failed" when `A` has a
  single column or rank one.
* `sglssnal()` and `cv.sglssnal()` now warn, once per call, when some lambdas did
  not converge within `maxit` iterations. Previously this was only visible in
  `fit$info` or with `verbose = 2`.
* A fit that converges on exactly its last allowed iteration is now reported as
  converged.
* `info$nnz` is now the number of nonzero coefficients. Previously it was the
  number of largest coefficients that make up 99.9% of the l1 norm, and 1 for an
  all-zero fit.
* New `print()` and `summary()` methods for fits. Fits now also store `group` and
  `call`, and cross-validated fits `cv_info$nfolds`.
* `summary(fit, A = A)` adds the degrees of freedom, AIC and BIC of each fit.
  Fits now also store `pfgroup` and `standardize`.
* The automatic lambda path now starts at the smallest lambda for which all
  coefficients are zero. Previously it started higher, by more than 25 times at
  the default `alpha` in our examples, and so spent many lambdas on empty models.
* `lambda_min_ratio` now defaults to `0.01` when `A` has fewer rows than columns.
  It is still `1e-4` otherwise.
* `sglssnal()` and `cv.sglssnal()` are now silent by default (`verbose = 0`). Use
  `verbose = 1` for the progress bar, of which `cv.sglssnal()` now shows one in
  total. `verbose = 2` prints one row per lambda, and `verbose = 3` a labeled
  solver trace. All progress goes to standard output.
* `coef()` and `predict()` have a new argument `s` to choose lambdas:
  `"lambda.min"` or `"lambda.1se"` for a cross-validated fit, or numeric values,
  interpolating linearly between fitted lambdas. Without it they return every
  lambda, as before.
* `cv.sglssnal()` now returns the standard errors of the cross-validation errors,
  `cv_info$cvsd`, and the index of the largest lambda within one standard error of
  the smallest error, `cv_info$cv_lambda_1se_id`. `print()` and `summary()` show
  both.
* `cv.sglssnal()` and `predict()` no longer fail with a C stack or infinite
  recursion error for a matrix of class `"AsIs"`.
* `riboflavin$A` is now a plain matrix. It had a leftover class `"AsIs"`, which
  made products with Matrix objects, and functions such as
  `sparsegl::sparsegl()`, fail.

# sglssnal 0.1.0

* Initial CRAN submission.
