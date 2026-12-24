# Changelog

## spliv 0.3.2

This release fixes the remaining defects from the independent audit of
0.3.0, except the S3 methods and printing pass, which is planned for
0.4.0.

### Changes in defaults and units

- [`spliv_conley()`](https://koren6684.github.io/spliv/reference/spliv_conley.md)
  now uses the Bartlett kernel by default. The uniform kernel more often
  gives a covariance matrix that is not positive semidefinite. Use
  `kernel = "uniform"` for the earlier default.
- `delta` now relaxes every excluded instrument, in UCI and LTZ, so
  results no longer depend on the order of the instruments. In 0.3.0 it
  relaxed only the first instrument listed, and LTZ with `delta`
  required one instrument. Use `grid$inst` to relax some instruments
  only.
- An explicit LTZ `prior` now covers the excluded instruments only, per
  residual SD of each instrument (raw with `scale_instrument = "none"`),
  as a patterned prior does; a scalar prior is accepted. A prior in the
  earlier layout (every column of Z, raw units) gives an error that
  explains the change; priors from the deprecated
  [`sp_prior_ltz()`](https://koren6684.github.io/spliv/reference/sp_prior_ltz.md)
  still work.
- `grid$gmin` and `grid$gmax` are now in the units of `delta` without a
  pattern as well as with one. `fit$grid$gamma_min` and `gamma_max`
  report the bounds on the raw coefficients.
- The instruments follow the outcome equation’s intercept, so
  `y ~ x - 1 | z` fits the same estimator as fixest and
  `AER::ivreg(y ~ x - 1 | z - 1)`. In 0.3.0 the intercept was added to
  the instruments only.

### Fixes

- Collinear controls are dropped with a warning, as in fixest; a
  collinear or absorbed treatment or excluded instrument is an error
  that names it, and an under-identified model (fewer excluded
  instruments than treatments) is an error. Constant and absorbed
  columns are detected with tolerances relative to each column’s scale,
  so a variable’s units no longer decide whether it is kept. In 0.3.0
  small-scale regressors and absorbed treatments vanished from the
  output silently.
- `fe = ~ a^b` adds the interaction of `a` and `b` as one fixed effect.
- `fe_engine = "lfe"` accepts integer and character ids.
- A cluster vector with one value per row of `data` is handled like a
  cluster formula: rows with a missing id are dropped, and the ids
  follow the rows kept. `cluster` without `vcov = "cluster"` now warns.
- `grid$steps = 1` and `steps = 0` no longer give wrong intervals: the
  UCI grid always contains the corners of the violation box, and `steps`
  must be a positive whole number. `grid$level` must be between 0 and 1.
- UCI and LTZ fits report `fit$first_stage`, the first-stage F statistic
  with the fit’s variance, and warn when it is below 10.
- [`spliv_conley()`](https://koren6684.github.io/spliv/reference/spliv_conley.md)
  errors when the kernel links nearly every pair of observations, which
  would shrink the standard errors toward zero as with a single cluster.
- [`spliv_sensitivity_path()`](https://koren6684.github.io/spliv/reference/spliv_sensitivity_path.md)
  works with its default `method`, computes the UCI closed-form terms
  once per path instead of at every `delta`, and records why a row is
  missing in its `error` column.
- BPE: eligibility is enforced by surfaces and exact tipping points;
  subset formulas are evaluated where they were written, so a local
  variable works and a global one of the same name is no longer used; a
  logical subset vector lines up with `data` when rows are dropped; rows
  with a missing subset value are dropped instead of joining the
  comparison group; the interval for the subset’s first stage as a share
  of the full-sample first stage accounts for the uncertainty in both;
  and (nearly) equal first stages return the Anderson-Rubin set instead
  of a singular-matrix error.
- [`spliv()`](https://koren6684.github.io/spliv/reference/spliv.md)
  validates the BPE thresholds;
  [`spliv_ri()`](https://koren6684.github.io/spliv/reference/spliv_ri.md)
  validates `draws` and `theta_points`, and with `delta > 0` rechecks
  the p-value on a finer grid of direct effects at `beta0` and next to
  the edges of the set.
- [`bpe_explore_subsets()`](https://koren6684.github.io/spliv/reference/bpe_explore_subsets.md)
  restores the global random-number state.
- [`print()`](https://rdrr.io/r/base/print.html) shows the number of
  observations, the standard errors, `delta` and the first-stage F, and,
  for `method = "bpe"` with `delta > 0`, the prior on the transport
  violation.

### Documentation

- [`?spliv`](https://koren6684.github.io/spliv/reference/spliv.md)
  documents the prior layout and units, the grid units, the treatment of
  several instruments, the intercept rule, cluster inputs and the
  supported fixed-effect syntax.
- The effective weight of a pattern is described as moving the estimate
  as much as a uniform direct effect, not as an equivalence of
  intervals.
- DESCRIPTION and README describe both randomization schemes, and README
  no longer says that
  [`spliv_ri()`](https://koren6684.github.io/spliv/reference/spliv_ri.md)
  supports BPE designs.

## spliv 0.3.1

This release fixes three defects found in an independent audit of 0.3.0.
Each returned a wrong number without a warning.

### Changes in results

- A transformed outcome is now fitted as written. In 0.3.0,
  `log(y) ~ x | z` silently fitted `y`, because the parser took the
  first variable on the left side. The left side is now evaluated
  (`log(y)`, `I(y^2)`, or a user function), and rows where it is not
  finite are dropped with a message.
- iid, HC1 and cluster standard errors now count the fixed effects
  absorbed by demeaning, as fixest does by default. In 0.3.0 they
  counted only the coefficients, so with two-way fixed effects and 4
  periods iid and HC1 standard errors were about 14 percent too small.
  Under clustered errors a fixed-effect dimension nested in the clusters
  is not counted. The correction reaches every UCI and LTZ interval,
  sensitivity path, tipping point, surface, the BPE diagnostics and
  [`spliv_ri()`](https://koren6684.github.io/spliv/reference/spliv_ri.md).
  Results now equal fixest’s defaults (with `fixef.rm = "none"`, since
  spliv keeps fixed-effect singletons); see “Standard errors” in
  [`?spliv`](https://koren6684.github.io/spliv/reference/spliv.md).
- With Conley standard errors, UCI and LTZ now use the same repaired
  covariance matrix. In 0.3.0 each repaired a different matrix when the
  Conley covariance was not positive semidefinite, so UCI at `delta = 0`
  and LTZ at a zero prior could disagree, and UCI could return a
  zero-width interval. UCI now repairs the full coefficient covariance
  at every value of the direct effect; when the joint score covariance
  is not positive semidefinite, UCI bounds, exact tipping points and
  surfaces are computed on a dense grid. Fits that need the repair now
  warn and record a note in `fit$warnings`.

### Other changes

- The BPE design audit now recognizes every variable in a transformed
  outcome.

## spliv 0.3.0

### Changes in results

- [`spliv_pattern()`](https://koren6684.github.io/spliv/reference/spliv_pattern.md)
  now defaults to `normalize = "mean_abs"`, so `delta` is the average
  direct effect across the estimation sample. The previous default,
  `"max_abs"`, made `delta` the direct effect where the pattern peaks,
  which understates how small the average violation is for skewed
  patterns. Set `normalize = "max_abs"` to reproduce results from
  earlier versions.
- Patterned direct effects now multiply the instrument residualized on
  fixed effects and controls, the same residualization behind
  `scale_instrument = "residual_sd"`. Results no longer depend on the
  instrument’s location. Models with fixed effects and no other controls
  give the same results as before. Patterned results in models with
  controls change; for the treatment coefficient, a uniform pattern
  still reproduces the default analysis exactly.
- [`spliv_tipping_point()`](https://koren6684.github.io/spliv/reference/spliv_tipping_point.md)
  now returns the exact tipping point by default, solved from the
  baseline fit, rather than the first grid value whose interval includes
  zero. Use `type = "grid"` for the previous behavior.

### Confirmatory BPE rebuilt

- `method = "bpe"` now fits a joint model. The instrument enters the
  outcome equation as a control, its interaction with membership outside
  the subset is the excluded instrument, and the treatment effect is
  identified by the difference between the subset’s first stage and the
  rest of the sample’s. The previous estimator subtracted the subset’s
  reduced form from the full-sample reduced form. The subset’s reduced
  form estimates the direct effect plus the treatment effect times the
  subset’s first stage, so any first stage in the subset was counted as
  a direct effect, and the equivalence check allowed a subset first
  stage large enough to absorb much of the treatment effect. The joint
  model does not need a zero first stage in the subset; when the
  subset’s first stage is zero, both estimators target the same
  parameter.
- The identifying assumption is transport: the instrument’s direct
  effect is the same inside and outside the subset.
  `spliv(method = "uci")` and `spliv(method = "ltz")` with a
  `bpe_design` bound violations of it: `delta` bounds how much larger
  the direct effect may be outside the subset than inside it, per
  residual SD of the instrument. A `violation_pattern` shapes that
  difference and is normalized among units outside the subset.
  [`spliv_sensitivity_path()`](https://koren6684.github.io/spliv/reference/spliv_sensitivity_path.md)
  and
  [`spliv_tipping_point()`](https://koren6684.github.io/spliv/reference/spliv_tipping_point.md)
  accept `bpe_design` in the same way.
- New `bpe_nuisance` argument. The default, `"by_subset"`, estimates
  fixed effects, controls, and the intercept separately inside and
  outside the subset; `"shared"` uses one set for the whole sample.
- Diagnostics report the first stage inside and outside the subset, the
  F statistic for their difference, and an Anderson-Rubin interval for
  the treatment effect that stays valid when the difference is weak and
  can be unbounded. Eligibility does not depend on the F statistic. The
  subset’s first stage as a share of the full-sample first stage is
  reported against `bpe_equiv_ratio` but does not determine eligibility.
- [`bpe_validate_design()`](https://koren6684.github.io/spliv/reference/bpe_validate_design.md)
  returns these diagnostics (class `spliv_bpe_validation`, with a
  [`print()`](https://rdrr.io/r/base/print.html) method), and
  [`print()`](https://rdrr.io/r/base/print.html) on a BPE fit shows
  them.
- The default `bpe_min_n_S` is now 200 observations in the subset and
  outside it (was 2000), a floor for estimating the subset-specific
  terms.
- Removed arguments: `bpe_kappa`, `bpe_equiv_margin`, `bpe_equiv_level`,
  `bpe_transport`, and `bpe_transport_kappa`.

### New features

- [`spliv_conley()`](https://koren6684.github.io/spliv/reference/spliv_conley.md)
  specifies Conley standard errors: spatial correlation within a
  distance cutoff in the same period (uniform or Bartlett kernel,
  great-circle or Euclidean distance) and serial correlation within a
  unit up to a lag (Bartlett weights). Pass it as `vcov` to
  [`spliv()`](https://koren6684.github.io/spliv/reference/spliv.md),
  paths, surfaces, BPE, and
  [`spliv_ri()`](https://koren6684.github.io/spliv/reference/spliv_ri.md).
  Results match a direct computation exactly and fixest’s
  `vcov_conley()` to within 1-2 percent in cross sections, the
  difference coming from fixest’s spherical distance approximation.

- [`spliv_ri()`](https://koren6684.github.io/spliv/reference/spliv_ri.md)
  runs randomization inference by shuffling the instrument.
  `scheme = "years"` shuffles whole periods across all units, which
  keeps each period’s spatial pattern; `scheme = "units"` gives each
  unit another unit’s instrument series, for instruments assigned to
  states, districts, or other clusters. `strata` restricts either
  permutation to groups, such as regions, within which assignment is
  exchangeable. Several rows may share a unit and period (for example
  survey respondents in a state). The test inverts the studentized
  Anderson-Rubin statistic over a grid of treatment effects, allows a
  bounded direct effect through `delta` (and a `violation_pattern`),
  uses every permutation when there are few, and drops rows without an
  instrument value in their assigned period.

- [`spliv_sensitivity_surface()`](https://koren6684.github.io/spliv/reference/spliv_sensitivity_surface.md)
  computes intervals over two sensitivity parameters: `delta` against a
  parameter of a family of violation patterns (UCI), or prior mean
  against prior SD (LTZ).
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
  interval bound nearest zero with the exact zero frontier, as a ggplot
  object when ggplot2 is installed and with base graphics otherwise.

- Pattern formulas now look up names that are not columns of `data` in
  the environment where the formula was written, as
  [`model.frame()`](https://rdrr.io/r/stats/model.frame.html) does, so
  patterns can be built inside functions.

- Every patterned fit and sensitivity path reports the pattern’s
  effective weight (`fit$violation_pattern$effective_weight`, and an
  `effective_weight` column in paths): the instrument-variation-weighted
  mean of the scaled pattern. With one instrument, a pattern with
  effective weight `w` moves the estimate as much as a uniform direct
  effect of `w * delta`. Fits note when a `max_abs` pattern has an
  effective weight below 0.2, and
  [`print()`](https://rdrr.io/r/base/print.html) shows the weight and
  any notes.

- [`spliv_pattern()`](https://koren6684.github.io/spliv/reference/spliv_pattern.md)
  gains `normalize = "mean_abs"`, which makes `delta` the average direct
  effect, and `normalize = "effective"`, which sets the effective weight
  to 1 so patterns can be compared at the same effective violation.

- Sensitivity paths store `residual_outcome_sd`, the standard deviation
  of the outcome after fixed effects and controls, for reporting `delta`
  as a share of the outcome’s residual variation.

- Paths gain `conf.low` and `conf.high` columns, matching fitted
  objects.

### Speed

- UCI intervals are computed in closed form from one baseline fit: at a
  fixed direct effect, the 2SLS estimate is linear and its variance is
  quadratic in that effect, so every grid point is evaluated without
  refitting. Because the bounds are attained at the corners of the
  direct-effect box, any grid that includes the corners gives the same
  intervals.
- Clustered variances sum scores with
  [`rowsum()`](https://rdrr.io/r/base/rowsum.html) instead of looping
  over clusters. On a 72,169-observation panel with 6,680 clusters, a
  21-step UCI path over 21 values of `delta` now takes under a second;
  in 0.2.1 it did not finish in four minutes.

### Deprecated

- [`sp_ltz()`](https://koren6684.github.io/spliv/reference/sp_ltz.md),
  [`sp_uci()`](https://koren6684.github.io/spliv/reference/sp_uci.md),
  [`sp_prior_ltz()`](https://koren6684.github.io/spliv/reference/sp_prior_ltz.md),
  [`sp_sensitivity_ltz_normal()`](https://koren6684.github.io/spliv/reference/sp_sensitivity_ltz_normal.md),
  [`sp_sensitivity_ltz_uniform01_as_normal()`](https://koren6684.github.io/spliv/reference/sp_sensitivity_ltz_uniform01_as_normal.md),
  [`sp_sensitivity_uci_support()`](https://koren6684.github.io/spliv/reference/sp_sensitivity_uci_support.md),
  and
  [`plot_sp_sensitivity()`](https://koren6684.github.io/spliv/reference/plot_sp_sensitivity.md)
  now warn and will be removed in the next release. Use
  [`spliv()`](https://koren6684.github.io/spliv/reference/spliv.md),
  [`spliv_sensitivity_path()`](https://koren6684.github.io/spliv/reference/spliv_sensitivity_path.md),
  and [`plot()`](https://rdrr.io/r/graphics/plot.default.html) instead.
- The `conf_low` and `conf_high` path columns duplicate `conf.low` and
  `conf.high` and will be removed in the next release.
- The unused [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods for
  class `plausexog_fit` were removed.

## spliv 0.2.1

CRAN release: 2026-08-03

- [`spliv_sensitivity_path()`](https://koren6684.github.io/spliv/reference/spliv_sensitivity_path.md)
  now reuses invariant formula parsing, complete-case filtering, model
  matrices, fixed-effect residualization, cluster alignment, pattern
  evaluation, instrument scaling, and 2SLS design calculations across
  its delta grid. This is an internal, numerically equivalent
  optimization: the public API and statistical results are not intended
  to change.
- [`spliv()`](https://koren6684.github.io/spliv/reference/spliv.md) is
  the sole recommended primary estimator.
- Fit objects now use class `spliv_fit`.
- Accidental legacy aliases present in the 0.1.x interface were removed
  from the public API, including the old `plausexog()`/`conley_*()`
  names and implementation helper exports.
- [`spliv()`](https://koren6684.github.io/spliv/reference/spliv.md) now
  defaults to conventional UCI at `delta = 0` when no sensitivity method
  or bound is supplied, and obsolete BPE arguments were removed.
- Confirmatory BPE equivalence intervals are now compared on the
  documented, unit-invariant scale: residual treatment standard
  deviations per one- residual-SD instrument shift. Raw and standardized
  diagnostics are retained separately. This corrects 0.1.x eligibility
  calculations that compared a raw coefficient interval with a
  scale-aware margin.
- Confirmatory BPE now requires a non-empty transportability rationale
  and uses the aligned `sampling` or `conservative` covariance modes in
  standalone validation and final estimation.
- Exploratory subset diagnostics retain first-stage F-statistics as
  descriptive information but no longer expose an F-threshold selection
  control.
- Numerical-equivalence, BPE invariance, fixed-effect,
  clustered-inference, edge-case, and plotting tests were expanded. No
  treatment-effect formula or sensitivity estimand was intentionally
  changed apart from the BPE equivalence-scale correction above.
- A finalized 72-case equivalent-computation benchmark was added under
  `dev/`. Corresponding sensitivity-interval endpoints agreed to
  numerical precision. The optimized sensitivity-path implementation was
  faster than repeated adjusted-outcome refitting in every benchmarked
  design. Allocated memory was substantially lower in many cases but was
  not uniformly lower, including one large design with approximately 25%
  greater allocation.

## spliv 0.2.0

- GitHub-only public API cleanup release. It was superseded by version
  0.2.1 before the corresponding CRAN update.

## spliv 0.1.1

CRAN release: 2026-07-29

- Include generated vignette metadata in source-package builds.
- Complete initial CRAN-readiness and portability checks.

## spliv 0.1.0

Initial public staging release. This version provides uniform and
patterned UCI/LTZ sensitivity analysis, sensitivity paths and tipping
points, fixed-effect residualization, confirmatory BPE
design/validation, and compatibility wrappers for the earlier
plausibly-exogenous API.
