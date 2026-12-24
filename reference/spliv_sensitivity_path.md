# Sensitivity Path over Delta Grid

Runs [`spliv()`](https://koren6684.github.io/spliv/reference/spliv.md)
repeatedly over a user-supplied `delta_grid` and returns a tidy
sensitivity-path object. This is the recommended workflow for patterned
or uniform sensitivity analysis: users should usually report how
intervals change over a range of `delta` values rather than selecting
one arbitrary sensitivity level.

## Usage

``` r
spliv_sensitivity_path(
  formula,
  data,
  method = c("uci", "ltz"),
  delta_grid = seq(0, 0.2, by = 0.01),
  violation_pattern = NULL,
  stop_on_error = TRUE,
  ...
)
```

## Arguments

- formula:

  IV formula `y ~ X | Z`.

- data:

  Data frame.

- method:

  One of `"uci"` or `"ltz"`. To trace the BPE transport assumption, pass
  `bpe_design` (and optionally `violation_pattern`) through `...`;
  `delta` then bounds how much larger the direct effect may be outside
  the BPE subset than inside it.

- delta_grid:

  Non-negative sensitivity grid. For UCI, each value `d` implies theta
  bounds `[-d, +d]`.

- violation_pattern:

  Optional
  [`spliv_pattern()`](https://koren6684.github.io/spliv/reference/spliv_pattern.md)
  object. If omitted, the path uses a uniform direct-effect pattern.

- stop_on_error:

  Logical; if `TRUE` (default), stop on the first failed fit. If
  `FALSE`, record `NA` rows and store the error message in the returned
  `error` column.

- ...:

  Additional named arguments passed through to
  [`spliv()`](https://koren6684.github.io/spliv/reference/spliv.md),
  such as `fe`, `vcov`, `cluster`, `scale_instrument`, or
  `grid = list(level = 0.95)`.

## Value

A data frame with class `c("spliv_sensitivity_path", "data.frame")`. The
returned object includes path columns such as `delta`, `method`,
`estimate`, `conf.low`, `conf.high`, `contains_zero`,
`effective_weight`, and pattern metadata, plus attributes containing the
original call, the supplied grid, grid and exact tipping points (see
[`spliv_tipping_point()`](https://koren6684.github.io/spliv/reference/spliv_tipping_point.md)),
and `residual_outcome_sd`, the standard deviation of the outcome after
fixed effects and exogenous controls, for reporting `delta` as a share
of the outcome's residual variation. The columns `conf_low` and
`conf_high` duplicate `conf.low` and `conf.high` and will be removed in
the next release.

## Examples

``` r
set.seed(5)
d <- data.frame(y = rnorm(80), x = rnorm(80), z = rnorm(80))
p <- spliv_sensitivity_path(y ~ x | z, d, method = "uci",
  delta_grid = c(0, 0.1), vcov = "hc1")
#> Warning: Weak first stage: F = 0.611 for `x` (below 10). UCI and LTZ intervals assume a strong first stage; the Anderson-Rubin test in spliv_ri() does not.
head(p)
#>          term delta method  estimate    conf.low conf.high    conf_low
#> 1 (Intercept)   0.0    uci  0.108665  -0.4663013 0.6836313  -0.4663013
#> 2           x   0.0    uci -1.979595  -6.9028208 2.9436307  -6.9028208
#> 3 (Intercept)   0.1    uci  0.108665  -0.6973215 1.0299906  -0.6973215
#> 4           x   0.1    uci -1.979595 -10.4825196 4.4046121 -10.4825196
#>   conf_high contains_zero          pattern_name pattern_type
#> 1 0.6836313          TRUE Uniform direct effect      uniform
#> 2 2.9436307          TRUE Uniform direct effect      uniform
#> 3 1.0299906          TRUE Uniform direct effect      uniform
#> 4 4.4046121          TRUE Uniform direct effect      uniform
#>   violation_pattern_used effective_weight scale_instrument nobs se theta_min
#> 1                  FALSE                1      residual_sd   80 NA       0.0
#> 2                  FALSE                1      residual_sd   80 NA       0.0
#> 3                  FALSE                1      residual_sd   80 NA      -0.1
#> 4                  FALSE                1      residual_sd   80 NA      -0.1
#>   theta_max baseline_estimate baseline_conf_low baseline_conf_high
#> 1       0.0          0.108665        -0.4663013          0.6836313
#> 2       0.0         -1.979595        -6.9028208          2.9436307
#> 3       0.1          0.108665        -0.4663013          0.6836313
#> 4       0.1         -1.979595        -6.9028208          2.9436307
#>   crosses_baseline_sign significant_at_level error
#> 1                  TRUE                FALSE  <NA>
#> 2                  TRUE                FALSE  <NA>
#> 3                  TRUE                FALSE  <NA>
#> 4                  TRUE                FALSE  <NA>
```
