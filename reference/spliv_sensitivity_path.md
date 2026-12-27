# How the result changes as the direct effect grows

Computes the interval of
[`spliv()`](https://koren6684.github.io/spliv/reference/spliv.md) for a
range of `delta` values, and the exact value at which it first includes
zero.

## Usage

``` r
spliv_sensitivity_path(
  formula,
  data,
  fe = NULL,
  vcov = "iid",
  cluster = NULL,
  method = c("uci", "ltz", "ar"),
  delta_grid = seq(0, 0.2, by = 0.01),
  violation_pattern = NULL,
  bpe_design = NULL,
  scale_instrument = c("residual_sd", "none"),
  level = 0.95
)

# S3 method for class 'spliv_sensitivity_path'
plot(
  x,
  term = x$term[1],
  xlab = expression(delta),
  ylab = paste("Effect of", term),
  ...
)
```

## Arguments

- formula:

  `y ~ x + w | z + w`, where `x` is the treatment, `z` the instrument,
  and `w` the controls, which belong on both sides.

- data:

  A data frame.

- fe:

  Fixed effects, as a one-sided formula such as `~ unit + year`. `a^b`
  is the interaction of `a` and `b`.

- vcov:

  Standard errors: `"iid"`, `"hc1"`, `"cluster"`, or the result of
  [`spliv_conley()`](https://koren6684.github.io/spliv/reference/spliv_conley.md).

- cluster:

  For `vcov = "cluster"`, a one-sided formula such as `~ unit` or a
  vector with one value per row.

- method:

  `"uci"`, `"ltz"`, or `"ar"`.

- delta_grid:

  Values of `delta`.

- violation_pattern:

  A
  [`spliv_pattern()`](https://koren6684.github.io/spliv/reference/spliv_pattern.md)
  or
  [`spliv_spillover()`](https://koren6684.github.io/spliv/reference/spliv_spillover.md).
  Without one, the direct effect is the same everywhere.

- bpe_design:

  A
  [`bpe_design()`](https://koren6684.github.io/spliv/reference/bpe_design.md),
  needed for `method = "bpe"`.

- scale_instrument:

  `"residual_sd"`, the default, or `"none"` to express `delta` per unit
  of the instrument.

- level:

  Confidence level.

- x:

  The result of `spliv_sensitivity_path()`.

- term:

  The treatment to plot; the first one by default.

- xlab, ylab:

  Axis labels.

- ...:

  Passed to [`plot()`](https://rdrr.io/r/graphics/plot.default.html).

## Value

A data frame of class `spliv_sensitivity_path` with one row per
treatment and value of `delta`. The attribute `residual_outcome_sd` is
the standard deviation of the outcome net of controls and fixed effects,
which can be used to report `delta` as a share of the variation in the
outcome.

## See also

[`spliv_tipping_point()`](https://koren6684.github.io/spliv/reference/spliv_tipping_point.md)

## Examples

``` r
set.seed(1)
d <- data.frame(z = rnorm(300), distance = runif(300))
d$x <- d$z + rnorm(300)
d$y <- d$x + rnorm(300)
path <- spliv_sensitivity_path(y ~ x | z, d, delta_grid = seq(0, 1, 0.1),
                               violation_pattern = spliv_pattern("Remote", ~ distance))
spliv_tipping_point(path)
#>         x 
#> 0.7790354 
plot(path)
```
