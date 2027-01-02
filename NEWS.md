# sglssnal (development version)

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
* `sglssnal()` now works with more than 65,535 columns. Previously it stopped with
  "SpMat::init(): requested size is too large".
* `sglssnal()` no longer fails with "eigen decomposition failed" when `A` has a
  single column or rank one.

# sglssnal 0.1.0

* Initial CRAN submission.
