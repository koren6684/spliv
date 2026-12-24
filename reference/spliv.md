# Patterned Sensitivity Analysis for Plausibly Exogenous IV

Main estimator for patterned sensitivity analysis of exclusion
violations in fixed-effect or residualized IV designs.

## Usage

``` r
spliv(
  formula,
  data,
  fe = NULL,
  fe_engine = c("fixest", "lfe"),
  vcov = c("iid", "hc1", "cluster"),
  cluster = NULL,
  method = c("uci", "ltz", "bpe"),
  prior = NULL,
  delta = NULL,
  violation_pattern = NULL,
  bpe_design = NULL,
  bpe_nuisance = c("by_subset", "shared"),
  bpe_min_n_S = 200,
  bpe_min_clusters_S = 30,
  bpe_min_varZ_S = 1e-06,
  bpe_equiv_ratio = 0.2,
  bpe_not_applicable = c("na", "error"),
  scale_instrument = c("residual_sd", "none"),
  grid = list()
)
```

## Arguments

- formula:

  IV formula `y ~ X | Z`. Ordinary exogenous controls must appear on
  both sides, for example `y ~ x + w | z + w`. The outcome may be a
  transformation such as `log(y)`; rows where it is not finite are
  dropped with a message. The instruments follow the outcome equation's
  intercept: `y ~ x - 1 | z` fits no intercept in either equation. A
  control collinear with other controls or the fixed effects is dropped
  with a warning; a treatment or excluded instrument that is collinear,
  or that the fixed effects absorb, is an error.

- data:

  Data frame.

- fe:

  Optional one-sided formula of fixed effects, such as `~ unit + year`.
  `a^b` adds the interaction of `a` and `b` as one fixed effect, as in
  fixest. Other fixest syntax (varying slopes) is not supported.

- fe_engine:

  FE demeaning engine, one of `"fixest"` or `"lfe"`.

- vcov:

  One of `"iid"`, `"hc1"`, or `"cluster"`, or a
  [`spliv_conley()`](https://koren6684.github.io/spliv/reference/spliv_conley.md)
  specification for Conley spatial and serial standard errors. See
  "Standard errors" in the Details of `spliv()` for the small-sample
  corrections.

- cluster:

  One-sided formula naming the cluster variable (`~ state`), or a vector
  with one cluster id per row of `data`. Rows with a missing cluster id
  are dropped. Required when `vcov = "cluster"` and ignored, with a
  warning, otherwise. Multiway clustering is not supported.

- method:

  One of `"uci"`, `"ltz"`, or `"bpe"`. The default is the conventional
  UCI analysis.

- prior:

  Optional LTZ prior, a list with `mu` and `Omega` (or `omega`) for the
  direct effects of the excluded instruments, in the units of `delta`:
  per residual SD of each instrument, or raw with
  `scale_instrument = "none"`. A scalar `mu` applies to every excluded
  instrument; `Omega` may be a scalar, a vector of variances or a square
  matrix with one row per excluded instrument. With `violation_pattern`,
  the prior is over the scalar pattern coefficient. Before spliv 0.3.2
  an explicit prior covered every column of Z in raw units; that layout
  now gives an error that explains the change.

- delta:

  Optional non-negative sensitivity magnitude. With
  `scale_instrument = "residual_sd"`, delta is the direct outcome effect
  of a one-residual-SD shift in an instrument. With
  `scale_instrument = "none"`, it is the raw direct-effect coefficient.
  Every excluded instrument is relaxed, so the results do not depend on
  the order of the instruments; give one value per instrument to relax
  them by different amounts, or name some in `grid$inst`. For UCI, delta
  gives the bounds `[-delta, +delta]` on each instrument's direct
  effect; for LTZ without an explicit prior, it is the standard
  deviation of a zero-mean normal prior on each.

- violation_pattern:

  Optional
  [`spliv_pattern()`](https://koren6684.github.io/spliv/reference/spliv_pattern.md)
  object describing how the direct effect of the instrument may vary
  across observations. If omitted, LTZ/UCI use the uniform direct-effect
  behavior. With `bpe_design`, the pattern shapes the transport
  violation outside the subset.

- bpe_design:

  A pre-specified
  [`bpe_design()`](https://koren6684.github.io/spliv/reference/bpe_design.md)
  object. Supplying it turns the model into the joint BPE model: the
  subset interaction `instrument x 1[outside subset]` becomes the
  excluded instrument and the instrument itself stays in the outcome
  equation, so its direct effect is estimated jointly with the treatment
  effect. With `method = "bpe"` this gives the point estimate; with
  `method = "uci"` or `"ltz"`, `delta` (and an optional
  `violation_pattern`) bounds how much larger the direct effect may be
  outside the subset than inside it. See Details.

- bpe_nuisance:

  `"by_subset"` (default) estimates fixed effects, controls, and the
  intercept separately inside and outside the subset, as subset
  regressions do; `"shared"` uses one set for the whole sample.

- bpe_min_n_S:

  Minimum number of observations required both in the subset and outside
  it. Default `200`. This is a floor for estimating the subset-specific
  terms; weak identification is handled by the Anderson-Rubin interval
  rather than by a sample-size or F threshold.

- bpe_min_clusters_S:

  Minimum number of clusters required both in the subset and outside it
  when `vcov = "cluster"`. Default `30`.

- bpe_min_varZ_S:

  Minimum residual variance of the instrument required in each group.
  Default `1e-6`.

- bpe_equiv_ratio:

  Reporting threshold for the subset's first stage as a share of the
  full-sample first stage. Reported in the diagnostics; it does not
  determine eligibility, because the joint model does not require a zero
  first stage in the subset. Default `0.2`.

- bpe_not_applicable:

  Behavior when the BPE eligibility checks fail. One of `"na"` (default)
  to return NA estimates, or `"error"` to stop.

- scale_instrument:

  One of `"residual_sd"` (default) or `"none"`.

- grid:

  List of UCI settings and the confidence level:

  - `level`: confidence level, between 0 and 1 (default 0.95).

  - `inst`: the excluded instruments to relax (default: all).

  - `delta`, or `gmin` and `gmax`: the bounds on each relaxed
    instrument's direct effect, in the units of `delta` (per residual
    SD, or raw with `scale_instrument = "none"`). Before spliv 0.3.2,
    `gmin` and `gmax` were in raw units without a pattern. The bounds
    actually applied to the raw coefficients are returned in
    `fit$grid$gamma_min` and `gamma_max`.

  - `steps`: grid points per instrument. The UCI bounds are exact
    whatever the value, because the closed form evaluates the corners of
    the box.

  With `violation_pattern`, `delta`, `gmin` and `gmax` bound the pattern
  coefficient instead.

## Value

Object of class `spliv_fit`.

## Details

UCI is the union of conventional IV confidence intervals over the
specified direct-effect bounds. LTZ propagates a local-to-zero prior
mean and covariance for the direct effect into the IV estimate and
uncertainty.

**Standard errors.** With \\n\\ observations and \\K\\ parameters,
`"iid"` uses RSS/(n - K), `"hc1"` multiplies the robust covariance by
n/(n - K), and `"cluster"` by G/(G - 1) (n - 1)/(n - K) with \\G\\
clusters. \\K\\ counts the coefficients and the fixed effects absorbed
by demeaning, as fixest does by default: the levels of each fixed-effect
dimension, less one for each dimension beyond the first. Under clustered
errors a dimension nested in the clusters is not counted. spliv applies
this rule to every dimension; fixest skips the check for other
dimensions when the cluster variable is itself a fixed effect, so the
two can differ in that case. Fixed-effect singletons are kept (fixest
drops them by default); they leave the estimates unchanged and make HC1
and cluster standard errors marginally larger. Conley standard errors
(see
[`spliv_conley()`](https://koren6684.github.io/spliv/reference/spliv_conley.md))
have no small-sample correction. Critical values are normal.

**First stage.** UCI and LTZ fits report `fit$first_stage`, the F
statistic for the excluded instruments in each treatment's first stage,
computed with the fit's variance. Below 10, spliv warns: UCI and LTZ
intervals assume a strong first stage, while the Anderson-Rubin test in
[`spliv_ri()`](https://koren6684.github.io/spliv/reference/spliv_ri.md)
does not.

`spliv` implements patterned sensitivity analysis for exclusion
violations in IV designs with fixed effects or other residualization
steps. Researchers can supply a theoretically motivated
[`spliv_pattern()`](https://koren6684.github.io/spliv/reference/spliv_pattern.md)
object to specify where direct effects of an instrument are expected to
be larger or smaller, and the package then scales LTZ/UCI sensitivity
along that pattern.

The package does not estimate an unrestricted direct-effect field.
Instead, researchers supply a structured pattern and ask whether
conclusions survive direct effects scaled along that pattern.

In applied work, users should usually vary `delta` over a range with
[`spliv_sensitivity_path()`](https://koren6684.github.io/spliv/reference/spliv_sensitivity_path.md)
rather than report one arbitrary sensitivity value.

Patterned sensitivity currently supports one endogenous treatment, one
excluded instrument, and one researcher-specified pattern at a time.

Confirmatory BPE is not a subgroup-search procedure. The researcher
supplies a pre-specified
[`bpe_design()`](https://koren6684.github.io/spliv/reference/bpe_design.md)
object with a substantive rationale and a transportability rationale.
The joint BPE model is \$\$y = \beta x + \gamma z + \textrm{nuisance} +
u, \quad x = \pi_S z + \kappa\\ z\\ 1\[\textrm{outside } S\] +
\textrm{nuisance} + v,\$\$ with \\z\\ 1\[\textrm{outside } S\]\\ as the
excluded instrument and \\z\\ as a control. It identifies \\\beta\\ when
the first stage differs between the subset and the rest of the sample
(\\\kappa \neq 0\\). It does not require a zero first stage in the
subset; when \\\pi_S = 0\\ it targets the same parameter as the earlier
plug-in BPE. Its identifying assumption is that the direct effect
\\\gamma\\ is the same inside and outside the subset. When \\\pi_S \neq
0\\, it also assumes that \\\beta\\ is the same inside and outside the
subset; with different effects the estimator returns
\\(\beta\_{out}\pi\_{out} - \beta_S\pi_S)/(\pi\_{out} - \pi_S)\\, which
puts negative weight on the subset. When \\\pi_S = 0\\, it estimates the
effect outside the subset. With `method = "uci"` or `"ltz"`, the model
adds \\\theta\\ d\\ \tilde z\\ 1\[\textrm{outside } S\] /
\sigma\_{\tilde z}\\, where \\\tilde z\\ is the residualized instrument,
\\d\\ is the optional `violation_pattern` (normalized among units
outside the subset), and `delta` bounds \\\|\theta\|\\.

`fit$bpe_diagnostics` reports the subset and outside first stages, the
first-stage F statistic for their difference, an Anderson-Rubin interval
for the treatment effect (robust to a weak difference, and possibly
unbounded), the subset's first stage as a share of the full-sample first
stage, and the full-sample IV estimate. Eligibility depends on the
pre-specification checks, subset and outside sizes, cluster counts, and
residual instrument variation, not on the F statistic.

## Examples

``` r
set.seed(1)
d <- data.frame(y = rnorm(60), x = rnorm(60), z = rnorm(60), w = rnorm(60))
fit <- spliv(y ~ x + w | z + w, d)
#> Warning: Weak first stage: F = 0.257 for `x` (below 10). UCI and LTZ intervals assume a strong first stage; the Anderson-Rubin test in spliv_ri() does not.
fit$estimates
#>          term   conf.low conf.high
#> 1 (Intercept) -0.3439308 0.6159157
#> 2           x -4.0703086 3.4365025
#> 3           w -0.3025500 0.1376759
```
