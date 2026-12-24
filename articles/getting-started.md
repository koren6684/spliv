# Getting started with spliv

## Baseline IV and uniform sensitivity

The [`spliv()`](https://koren6684.github.io/spliv/reference/spliv.md)
estimator accepts the usual IV formula `y ~ X | Z`. Ordinary exogenous
controls belong on both sides, as in `y ~ x + w | z + w`. With no method
or bound supplied, the baseline is UCI at `delta = 0`; a positive
`delta` allows a bounded uniform direct effect. On the default scale,
`delta` is an outcome-unit direct effect for a one-residual-SD
instrument shift.

``` r

baseline <- spliv(f, d, vcov = "hc1")
baseline$estimates
#>          term   conf.low conf.high
#> 1 (Intercept) -0.1605207 0.1107809
#> 2           x  0.9391974 1.6391314
#> 3           w -0.0851201 0.3415725
uniform <- spliv(f, d, method = "uci", delta = 0.20, vcov = "hc1",
                 grid = list(steps = 9))
uniform$estimates
#>          term   conf.low conf.high
#> 1 (Intercept) -0.2340356 0.1964620
#> 2           x  0.3485695 2.2672576
#> 3           w -0.3722147 0.6281993
```

## A patterned UCI/LTZ analysis

Patterns are explicit objects with a substantive rationale. Here the
direct effect is allowed to be larger where the synthetic exposure is
larger.

``` r

pattern <- spliv_pattern(
  name = "Exposure pattern", pattern = ~ exposure,
  rationale = "The alternative channel is stronger at higher exposure.",
  variables_used = "exposure", pattern_type = "theory_defined",
  normalize = "mean_abs"
)
spliv_eval_pattern(pattern, d)[1:5]
#> [1] 0.4690421 1.6932098 1.8039876 1.8004664 0.1685308
patterned_uci <- spliv(f, d, method = "uci", delta = 0.20, vcov = "hc1",
                       violation_pattern = pattern, grid = list(steps = 9))
patterned_ltz <- spliv(f, d, method = "ltz", delta = 0.20, vcov = "hc1",
                       violation_pattern = pattern)
patterned_uci$estimates
#>          term   conf.low conf.high
#> 1 (Intercept) -0.2359640 0.1961257
#> 2           x  0.3861091 2.2235948
#> 3           w -0.3568389 0.6136213
patterned_ltz$estimates
#>          term    estimate  std.error   conf.low conf.high
#> 1 (Intercept) -0.02486991 0.09275306 -0.2066626 0.1569228
#> 2           x  1.28916439 0.52371572  0.2627004 2.3156283
#> 3           w  0.12822619 0.25438896 -0.3703670 0.6268194
patterned_uci$violation_pattern$effective_weight
#> [1] 0.9217414
```

The effective weight says how much the pattern moves the estimate
relative to a uniform direct effect of the same `delta`. With one
instrument, a pattern with effective weight `w` moves the estimate as
much as a uniform direct effect of `w * delta`; the intervals differ
because the standard errors do. Under the default
`normalize = "mean_abs"`, `delta` is the average direct effect; under
`normalize = "max_abs"`, it is the direct effect where the pattern
peaks; `normalize = "effective"` sets `w = 1`, so patterns can be
compared at the same effective violation.

## Sensitivity paths and tipping points

Paths make the sensitivity grid explicit. The tipping point is the
smallest `delta` at which the interval includes zero.
[`spliv_tipping_point()`](https://koren6684.github.io/spliv/reference/spliv_tipping_point.md)
solves for it exactly from the baseline fit; `type = "grid"` returns the
first grid value whose interval includes zero.

``` r

path <- spliv_sensitivity_path(
  f, d, method = "uci", delta_grid = seq(0, 0.30, by = 0.05),
  vcov = "hc1", violation_pattern = pattern
)
head(path)
#>          term delta method    estimate   conf.low conf.high   conf_low
#> 1 (Intercept)  0.00    uci -0.02486991 -0.1605207 0.1107809 -0.1605207
#> 2           x  0.00    uci  1.28916439  0.9391974 1.6391314  0.9391974
#> 3           w  0.00    uci  0.12822619 -0.0851201 0.3415725 -0.0851201
#> 4 (Intercept)  0.05    uci -0.02486991 -0.1758012 0.1288515 -0.1758012
#> 5           x  0.05    uci  1.28916439  0.8155710 1.7721735  0.8155710
#> 6           w  0.05    uci  0.12822619 -0.1454135 0.4019633 -0.1454135
#>   conf_high contains_zero     pattern_name   pattern_type
#> 1 0.1107809          TRUE Exposure pattern theory_defined
#> 2 1.6391314         FALSE Exposure pattern theory_defined
#> 3 0.3415725          TRUE Exposure pattern theory_defined
#> 4 0.1288515          TRUE Exposure pattern theory_defined
#> 5 1.7721735         FALSE Exposure pattern theory_defined
#> 6 0.4019633          TRUE Exposure pattern theory_defined
#>   violation_pattern_used effective_weight scale_instrument nobs se theta_min
#> 1                   TRUE        0.9217414      residual_sd  240 NA      0.00
#> 2                   TRUE        0.9217414      residual_sd  240 NA      0.00
#> 3                   TRUE        0.9217414      residual_sd  240 NA      0.00
#> 4                   TRUE        0.9217414      residual_sd  240 NA     -0.05
#> 5                   TRUE        0.9217414      residual_sd  240 NA     -0.05
#> 6                   TRUE        0.9217414      residual_sd  240 NA     -0.05
#>   theta_max baseline_estimate baseline_conf_low baseline_conf_high
#> 1      0.00       -0.02486991        -0.1605207          0.1107809
#> 2      0.00        1.28916439         0.9391974          1.6391314
#> 3      0.00        0.12822619        -0.0851201          0.3415725
#> 4      0.05       -0.02486991        -0.1605207          0.1107809
#> 5      0.05        1.28916439         0.9391974          1.6391314
#> 6      0.05        0.12822619        -0.0851201          0.3415725
#>   crosses_baseline_sign significant_at_level error
#> 1                  TRUE                FALSE  <NA>
#> 2                 FALSE                 TRUE  <NA>
#> 3                  TRUE                FALSE  <NA>
#> 4                  TRUE                FALSE  <NA>
#> 5                 FALSE                 TRUE  <NA>
#> 6                  TRUE                FALSE  <NA>
spliv_tipping_point(path)
#> (Intercept)           x           w 
#>   0.0000000   0.3193456   0.0000000 
#> attr(,"message")
#>                                (Intercept) 
#> "Baseline interval already includes zero." 
#>                                          x 
#>                                         "" 
#>                                          w 
#> "Baseline interval already includes zero."
spliv_tipping_point(path, type = "grid")
#> (Intercept)           x           w 
#>           0          NA           0 
#> attr(,"message")
#>                                             (Intercept) 
#>              "Baseline interval already includes zero." 
#>                                                       x 
#> "No zero crossing occurred on the supplied delta grid." 
#>                                                       w 
#>              "Baseline interval already includes zero."
```

## Two-dimensional sensitivity surfaces

A sensitivity surface varies two parameters at once. With UCI, the
second axis indexes a family of violation patterns; here, how sharply
the direct effect rises with exposure. The black line is the exact
frontier where the interval first includes zero.

``` r

steepness <- function(k) spliv_pattern(
  ~ exposure^k, name = "Exposure pattern",
  rationale = "The alternative channel is stronger at higher exposure."
)
surface <- spliv_sensitivity_surface(
  f, d, method = "uci", delta_grid = seq(0, 0.6, by = 0.02),
  pattern = steepness, pattern_values = c(0.5, 1, 2, 4),
  pattern_label = "Exponent on exposure", vcov = "hc1"
)
attr(surface, "frontier")
#>     x         y
#> 1 0.5 0.3124258
#> 2 1.0 0.3193456
#> 3 2.0 0.3249352
#> 4 4.0 0.3298357
plot(surface)
```

![](getting-started_files/figure-html/surface-1.png)

With LTZ, the axes are the prior mean and SD of the direct effect:

``` r

ltz_surface <- spliv_sensitivity_surface(
  f, d, method = "ltz", delta_grid = seq(0, 0.6, by = 0.02),
  mean_grid = seq(-0.3, 0.3, by = 0.05), vcov = "hc1"
)
plot(ltz_surface)
```

![](getting-started_files/figure-html/surface-ltz-1.png)

## Spatial panels: Conley standard errors and randomization inference

[`spliv_conley()`](https://koren6684.github.io/spliv/reference/spliv_conley.md)
allows scores to be correlated within a distance cutoff in the same
period and within a unit across periods.
[`spliv_ri()`](https://koren6684.github.io/spliv/reference/spliv_ri.md)
shuffles whole years of the instrument across all units and inverts the
studentized Anderson-Rubin statistic.

``` r

set.seed(7)
cells <- data.frame(id = 1:100, lat = runif(100, -5, 5), lon = runif(100, 30, 40))
p <- merge(cells, data.frame(year = 2001:2008))
shock <- rnorm(8)
p$z <- shock[p$year - 2000] * (1 + 0.5 * cos(p$lat)) + rnorm(nrow(p), sd = 0.5)
p$x <- 0.8 * p$z + rnorm(nrow(p))
p$y <- 0.5 * p$x + rnorm(nrow(p))

cv <- spliv_conley(~ lat, ~ lon, cutoff = 300, unit = ~ id, time = ~ year, lag = 2)
spliv(y ~ x | z, p, fe = ~ id + year, vcov = cv, method = "ltz", delta = 0)$estimates
#>   term  estimate  std.error  conf.low conf.high
#> 1    x 0.4725785 0.07311555 0.3292747 0.6158824

spliv_ri(y ~ x | z, p, unit = ~ id, time = ~ year, fe = ~ id + year,
         vcov = cv, draws = 199, seed = 1)
#> spliv randomization inference (shuffle periods, 199 draws)
#>   treatment: x   instrument: z   covariance: conley 
#>   2SLS estimate: 0.4726 
#>   p-value for beta = 0 : 0.005 
#>   95% randomization-inference set: [0.3136, 0.6755]
```

## Confirmatory BPE design and transport sensitivity

BPE uses an outcome-independent subset, specified before examining the
outcome analysis, where the instrument should not move the treatment.
[`spliv()`](https://koren6684.github.io/spliv/reference/spliv.md)
estimates the treatment effect from the difference between the subset’s
first stage and the rest of the sample’s, with the instrument’s direct
effect estimated as a control. The subset’s first stage does not have to
be zero. The identifying assumption is transport: the direct effect is
the same inside and outside the subset. The design record requires a
non-empty transportability rationale. When the subset’s first stage is
not zero, the estimator also assumes that the treatment effect is the
same inside and outside the subset; when it is zero, the estimate is the
effect outside the subset.

``` r

design <- bpe_design(
  name = "Theory-defined inactive subset", subset = ~ inactive,
  rationale = "The treatment channel is absent in the inactive subset.",
  variables_used = "inactive", subset_type = "theory_defined",
  pre_specified = TRUE,
  transportability_rationale = "The instrument's direct effect is the same in both subsets."
)
# 120 observations per subset; the default floor is 200.
validation <- bpe_validate_design(f, d, design = design, vcov = "hc1",
                                  bpe_min_n_S = 100)
validation
#> BPE design: Theory-defined inactive subset (nuisance: by_subset) 
#>   observations in subset / outside: 120 / 120 
#>   first stage in subset: -0.06007 [-0.2633, 0.1432] ; outside: 0.9782 ; full sample: 0.3873 
#>   subset first stage as a share of the full-sample first stage: [-0.7285, 0.4183] 
#>   first-stage F for the subset difference: 52.66 
#>   Anderson-Rubin interval: [1.09, 1.649] 
#>   BPE eligibility checks passed.

bpe_fit <- spliv(f, d, method = "bpe", bpe_design = design, vcov = "hc1",
                 bpe_min_n_S = 100)
bpe_fit$estimates[bpe_fit$estimates$term == "x", ]
#>   term estimate std.error conf.low conf.high
#> 1    x 1.351342 0.1368732 1.083075  1.619609
```

The Anderson-Rubin interval in the validation record stays valid when
the first-stage difference is weak and can be unbounded; eligibility
does not depend on the F statistic. With `method = "uci"` or `"ltz"`,
`delta` bounds how much larger the direct effect may be outside the
subset than inside it:

``` r

transport <- spliv_sensitivity_path(f, d, method = "uci", bpe_design = design,
                                    delta_grid = seq(0, 0.5, by = 0.05),
                                    vcov = "hc1", bpe_min_n_S = 100)
spliv_tipping_point(transport)["x"]
#>        x 
#> 1.012601
```

[`bpe_explore_subsets()`](https://koren6684.github.io/spliv/reference/bpe_explore_subsets.md)
is available for transparent exploratory diagnostics, but exploratory
subgroup search and selecting the first passing rule are not
confirmatory BPE. Confirmatory claims require a pre-specified design and
a reported validation record.
