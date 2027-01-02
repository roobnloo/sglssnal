# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this package is

`sglssnal` is an R/RcppArmadillo port of the SSNAL (semismooth Newton
augmented Lagrangian) sparse-group-lasso solver from Zhang, Zhang, Sun & Toh
(2020), *Mathematical Programming* 179:223-263 — ported from the MATLAB
reference at https://github.com/YangjingZhang/SparseGroupLasso. It solves
\(\min_x \tfrac1{2n}\|Ax-b\|_2^2 + \alpha\lambda\|x\|_1 + (1-\alpha)\lambda\sum_i w_i\|x_{G_i}\|_2\)
by applying a second-order (semismooth Newton) method to the *dual* problem,
rather than first-order descent on the primal — that's the paper's whole
point and the reason the C++ core looks the way it does. Working toward a
CRAN submission; see the repo's GitHub issues for the current punch list
(MATLAB-port gaps and CRAN-prep items).

## Commands

Standard devtools workflow — no Makefile or CI config in this repo.

```r
# After editing any src/*.cpp signature (new/changed [[Rcpp::export]]):
Rcpp::compileAttributes()   # regenerates R/RcppExports.R and src/RcppExports.cpp

# After editing roxygen comments in R/*.R:
devtools::document()        # regenerates man/*.Rd and NAMESPACE

devtools::load_all()        # compile + load for interactive use
devtools::test()            # full test suite
devtools::test_active_file()          # just the currently open test file
testthat::test_file("tests/testthat/test-sglssnal.R")  # one file by path
devtools::check()           # R CMD check equivalent
```

`Config/testthat/edition: 3` — write new tests in testthat 3e style
(`expect_snapshot`, self-contained tests, no reliance on global state left
by other tests).

## Architecture

**Two-layer split: R does path/CV orchestration and preprocessing; C++ does
the actual optimization.** Every numerically heavy loop (the augmented
Lagrangian outer loop and the semismooth Newton inner loop) lives in
`src/`; `R/` never touches primal/dual iterates directly except to pass
them across the Rcpp boundary as warm starts.

**Sparse/dense duality via C++ templates, not R dispatch.** Every solver
function in `src/` (`sglssnal_main`, `sglssn_conjgrad`, `conjgrad_linsolver`,
`mat_ssn`/`mat2_ssn`) is templated on `MatType` (`arma::sp_mat` or
`arma::mat`), instantiated explicitly for both at the bottom of each file,
and exposed as two separate `[[Rcpp::export]]` entry points
(`sglssnal_main_interface` / `sglssnal_main_interface_dense`). `R/sglssnal.R`
picks which one to call via `inherits(A, "sparseMatrix")`. When adding a
solver-level feature, it needs to go in the templated function so both
paths get it, not into a single instantiation.

**C++ call chain, one AL outer iteration:**
`sglssnal_main` (outer augmented-Lagrangian loop; adapts penalty `sigma`,
checks one of four `stopopt` stopping criteria) calls
`sglssn_conjgrad` (inner semismooth-Newton loop on the AL subproblem) once
per outer iteration, which calls `conjgrad_linsolver` for the Newton
direction. When the previous lambda's Newton systems were not solved by
matrix-free iterations, `sigma` starts at 0.04 times its last value
(`sigma_start`), which saves a quarter or so of the Newton steps; with
matrix-free iterations a larger `sigma` costs more than it saves. Such a fit
takes up to two extra outer iterations to get well inside `stoptol`
(`extra_steps`); without them some fits are less accurate than from a cold start.
Rounding errors in `x` grow in proportion to `sigma`, so at a very small `stoptol`
the Newton loop can stop short of its tolerance (`breakyes` 7). `sigma` then goes
down, and `path_solver()` passes the limit found on to the next lambda (`sigma_max`).
`conjgrad_linsolver` picks one of three solver modes based on `n` and the active-set
size (`nnz` of the current primal iterate, not `A`'s own sparsity). All three
work with the same factor `D = A_J M^{1/2}` (`A_J` the active columns, `M` the
generalized Jacobian of the prox, one identity-plus-rank-one block per group;
see `ActiveSet`), and the Newton matrix is `I + D D^T`. Mode 1
builds that dense `n x n` system and solves it with `arma::solve`, unless `A` is
sparse and a capped number of iterations will do (`max_trial_iterations_on_rows`);
mode 2 builds the dense, reduced Woodbury system `I + D^T D`; mode 3 (the
large/dense regime, matching the `conjgrad`-flavored naming) never
materializes either and instead runs `psqmrGL` — a hand-ported preconditioned
symmetric QMR, genuinely iterative and matrix-free. With more active columns
than rows it works on the `n x n` system group by group (`newton_times`), so
that `A_J` is read from memory once per iteration. Before factorizing, mode 2
gives `psqmrGL` a capped number of iterations worth about as much as the
factorization: matrix-free for a sparse `A` (`max_trial_iterations`), otherwise
with the cached Gram matrix once it has 500 columns
(`max_gram_trial_iterations`). The Gram matrix `A_J^T A_J` of mode 2 comes from a
`GramCache` (`src/gram_cache.h`) that lives as long as the path, held by R as an
external pointer: active sets change little, so most of it is already there.
Modes 1 and 2's dense systems aren't a
sparsity leak from `A`: they're Gram-type objects (`D D^T`, `D^T D`)
that are generically dense even when `A` itself is sparse, so storing them
sparse would buy nothing. A sparse `A`'s active columns are read in place
(`SparseColumns`); `D` is never formed for them. `findstep_impl` does the line search.
`norm_ops.cpp` (`proximal_l1`, `proximal_combo`, `group_l2_norm`) supplies the
prox primitives — `proximal_combo` in particular implements the
paper's Prop. 2.1 decomposition (soft-threshold then per-group ℓ2
projection) that the whole algorithm is built on.

**Group structure is a single membership vector, converted internally to
index lists.** The public API takes `group` (length-`p`, `group[j]` is the
group id of column `j` of `A`, à la `sparsegl`/`gglasso`; ids need not be
contiguous or sorted). `group_structure()` (`R/group_structure.R`) derives
the group ordering from `sort(unique(group))`, builds a stable permutation
(`order(codes, seq_along(codes))`, breaking ties by original position rather
than relying on `order()`'s own tie-breaking behavior) grouping same-id
coordinates into contiguous blocks, and from that builds a `GroupStruct`
(`src/group_struct.h`): the
coordinates of each group in turn plus group boundaries, consumed directly by
the C++ solvers. There is deliberately no `p x p` permutation matrix: Armadillo
cannot hold one for `p > 65535`. `pfgroup` (per-group weight) is
indexed by that same `sort(unique(group))` order, not by first-appearance
order in `group`. Because a membership vector can't assign one coordinate
to two groups, this also forecloses overlapping-group input by
construction — the underlying SSNAL method only supports a true partition
(Assumption 1.1 in Zhang et al. 2020), so this isn't just a convenience.

**Preprocessing happens in R, at two different layers of the pipeline.**
`sglssnal()` (`R/sglssnal.R`) mean-centers `b` and the columns of a dense `A`,
and standardizes columns by their centered standard deviation (`column_sd()`),
*before* calling into C++, then un-scales the returned coefficients and recovers
the intercept from the means afterward. The C++ solver still minimizes
`1/2 ||Ax - b||^2 + penalty` over columns of unit norm: `sglssnal()` multiplies
`lambda` by `lambda_unit` (`sqrt(n)`, or `n` without standardizing) on the way in
and converts the objective and the dual variables on the way out. So `lambda`,
`obj`, `y` and `z` in a fit are in the public units, and anything that works with
the solver's units, such as `degrees_of_freedom()`, has to convert. A sparse `A`
is not centered in R, since that would densify it. Instead the C++ solver (`intercept = TRUE`) centers implicitly:
`y` is kept summing to zero, products `A * x` are re-centered, and
`conjgrad_linsolver` (`center = TRUE`) applies a rank-one correction in each
of its three solver modes. The Lipschitz constant (`Lip`, needed by the outer loop) is
computed by `compute_lip()` (`R/lipschitz.R`) from the preprocessed `A`: from
the smaller Gram matrix for a dense `A`, and matrix-free for a sparse one (with
the centering applied implicitly when there is an intercept).

**A tall `A` is compressed first.** When `should_compress()`
(`R/compress_rows.R`) says so, the preprocessed `A` and `b` are replaced by the
`R` factor of `cbind(A, b)`, which has about `p` rows and the same inner
products, so the solver takes the same steps. The new rows are no longer
observations: the solver runs with `intercept = FALSE` (centering is already
done), and `y` is mapped back to length `n` at the end. A tall sparse `A` gets
the same treatment when it has at least `p^2` stored entries
(`should_compress_sparse()`), except that `R` is the pivoted Cholesky factor of
the centered Gram matrix (`compress_rows_sparse()`), since a QR factorization
would fill in. The compressed `A` is dense, so it takes the dense entry point.

**Lambda path = warm-started loop, not a single call.** `sglssnal()` always
fits a full descending path of lambda values (auto-generated from
`lambda_max()`, the smallest lambda with an all-zero solution, if not supplied), reusing the previous fit's
`x`/`y`/`z` as the warm start for the next, smaller lambda — this is why
`x0`/`y0`/`z0` warm-start args exist on the public API at all.

**Each lambda is solved on a working set of groups.** `path_solver()`
(`R/screening.R`) passes the C++ solver only the groups that were active before
or that the sequential strong rule keeps, then checks the optimality conditions
of the rest and repeats the fit with any that fail. Once the working set exceeds
half of the columns, or if `A` is small to begin with, all of `A` is used. The
working set is append-only, because the Gram cache goes by column position.

**`cv.sglssnal()` fits the full dataset first, then folds.** It calls
`sglssnal()` once on all the data purely to establish the lambda path
(this fit becomes the object ultimately returned, not a fold-average),
then loops over folds refitting the same
path with a looser `stoptolcv`. Default fold assignment is contiguous
blocks of `1:n`, not a random shuffle.

**`s` in `coef()` and `predict()` is handled in one place.** `solution_at()`
(`R/lambda_selection.R`) turns it into coefficients and intercepts: the path as
fitted for `NULL`, the selected columns for `"lambda.min"` and `"lambda.1se"`,
and linear interpolation for numbers. `cv_info$cvm` and `cv_info$cvsd` are both
on the scale of a squared error summed over all observations, not a mean.

**Console output goes to standard output, and only on request.** `verbose = 0`
is the default. Progress uses `cat()` in R and `Rprintf()` in C++ (only for the
`verbose = 3` trace), so that one stream carries all of it. Non-convergence is
always a `warning()` of class `sglssnal_not_converged`; `cv.sglssnal()` muffles
it for its individual fits and issues one of its own. The helpers are in
`R/output.R`, and the trace's columns are explained by `trace_legend()`.

## Vendored skills

`.claude/skills/` is gitignored — it holds Claude Code skills copied from
[posit-dev/skills](https://github.com/posit-dev/skills), not authored for
this repo, so copies aren't checked in to avoid drifting out of sync with
upstream. To reinstall:

```sh
git clone --depth 1 https://github.com/posit-dev/skills.git /tmp/posit-skills
mkdir -p .claude/skills
cp -R /tmp/posit-skills/r-lib/cran-extrachecks .claude/skills/
cp -R /tmp/posit-skills/r-lib/r-package-development .claude/skills/
cp -R /tmp/posit-skills/r-lib/testing-r-packages .claude/skills/
cp -R /tmp/posit-skills/posit-dev/review-testing .claude/skills/
cp -R /tmp/posit-skills/open-source/create-release-checklist .claude/skills/
rm -rf /tmp/posit-skills
```

Relevant to CRAN prep: `cran-extrachecks`, `r-package-development`,
`testing-r-packages`, `review-testing`, `create-release-checklist`.
