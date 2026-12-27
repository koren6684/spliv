# Changelog

## spliv 0.4.0

This version is a rewrite with fewer functions. Estimates and intervals
are the same as in 0.3.2, with the exceptions listed below.

### New

- [`spliv_spillover()`](https://koren6684.github.io/spliv/reference/spliv_spillover.md)
  describes direct effects of the instrument that come from nearby
  places, by distance or through a matrix of exposures.
- Patterns work with several excluded instruments. Each instrument has a
  direct effect of its own size with the same pattern.
- `method = "ar"` in
  [`spliv()`](https://koren6684.github.io/spliv/reference/spliv.md) and
  [`spliv_sensitivity_path()`](https://koren6684.github.io/spliv/reference/spliv_sensitivity_path.md):
  Anderson-Rubin tests, confidence sets and tipping points that allow
  for a direct effect and remain valid when the instrument is weak.
- `spliv_conley(lag = Inf)` allows for any correlation over time within
  a unit.
- [`spliv()`](https://koren6684.github.io/spliv/reference/spliv.md)
  reports the 2SLS estimate next to every interval.
- `level` is now an argument, and `delta` accepts a matrix with a lower
  and an upper bound for each instrument. These replace `grid`.

### Changes in results

- Intervals for patterns in models with several fixed effects now equal
  those from refitting the model without the direct effect. Before, the
  standard error did not account for the part of the direct effect that
  the fixed effects absorb. Tipping points change by less than one
  percent in typical panels.
- Results are reported for the treatments, and no longer for the
  controls.
- A BPE design needs one `rationale` and no minimum number of
  observations or clusters. The numbers of rows and the first stages are
  part of the result.

### Removed

- The functions deprecated in 0.3.0: `sp_uci()`, `sp_ltz()`,
  `sp_prior_ltz()`, `sp_sensitivity_uci_support()`,
  `sp_sensitivity_ltz_normal()`,
  `sp_sensitivity_ltz_uniform01_as_normal()`, and
  `plot_sp_sensitivity()`.
- `bpe_explore_subsets()`, `bpe_eval_subset()`, `bpe_validate_design()`,
  and `spliv_eval_pattern()`. `spliv(method = "bpe")` reports the
  diagnostics of a design.
- `fe_engine`; fixed effects are always removed with `fixest`.

## spliv 0.3.2

- The default Conley kernel is Bartlett. `delta` relaxes every excluded
  instrument, and an LTZ `prior` covers the excluded instruments only,
  per standard deviation.
- Collinear controls are dropped with a warning; a collinear treatment
  or instrument is an error.
- A first-stage F statistic is part of every fit.

## spliv 0.3.1

- Transformed outcomes such as `log(y)` are fitted as written. Before,
  `y` was fitted instead.
- Standard errors count the fixed effects, as in `fixest`.

## spliv 0.3.0

- [`spliv_pattern()`](https://koren6684.github.io/spliv/reference/spliv_pattern.md)
  scales patterns by their average by default, so that `delta` is the
  average direct effect. Fits report the effective weight.
- [`spliv_tipping_point()`](https://koren6684.github.io/spliv/reference/spliv_tipping_point.md)
  solves for the exact tipping point.
- The BPE estimator is now a joint model of the treatment and direct
  effect.
- New:
  [`spliv_conley()`](https://koren6684.github.io/spliv/reference/spliv_conley.md),
  [`spliv_ri()`](https://koren6684.github.io/spliv/reference/spliv_ri.md),
  and
  [`spliv_sensitivity_surface()`](https://koren6684.github.io/spliv/reference/spliv_sensitivity_surface.md).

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
