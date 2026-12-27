# Sensitivity to two features of the direct effect at once

With `method = "uci"`, the surface varies the size of the direct effect
and one feature of its pattern, such as how far from a border it
reaches. With `method = "ltz"`, it varies the prior mean and standard
deviation of the direct effect.

## Usage

``` r
spliv_sensitivity_surface(
  formula,
  data,
  fe = NULL,
  vcov = "iid",
  cluster = NULL,
  method = c("uci", "ltz"),
  delta_grid = seq(0, 0.2, by = 0.01),
  pattern = NULL,
  pattern_values = NULL,
  mean_grid = NULL,
  violation_pattern = NULL,
  bpe_design = NULL,
  scale_instrument = c("residual_sd", "none"),
  level = 0.95
)

# S3 method for class 'spliv_surface'
plot(x, xlab = "x", ylab = expression(delta), ...)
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

  `"uci"` or `"ltz"`.

- delta_grid:

  Values of `delta`, the bound or the prior standard deviation of the
  direct effect.

- pattern:

  For `"uci"`, a function that takes one number and returns a
  [`spliv_pattern()`](https://koren6684.github.io/spliv/reference/spliv_pattern.md)
  or
  [`spliv_spillover()`](https://koren6684.github.io/spliv/reference/spliv_spillover.md).

- pattern_values:

  For `"uci"`, the numbers to pass to `pattern`.

- mean_grid:

  For `"ltz"`, values of the prior mean.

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

  The result of `spliv_sensitivity_surface()`.

- xlab, ylab:

  Axis labels.

- ...:

  Passed to
  [`graphics::image()`](https://rdrr.io/r/graphics/image.html).

## Value

A data frame of class `spliv_surface` with the interval for every
combination of `x` (the feature of the pattern, or the prior mean) and
`delta`. The attribute `tipping_point` holds the exact `delta` that
overturns the result for each `x`.

## Details

The plot shows the end of the interval that is closest to zero. The
thick line marks the direct effect that overturns the result.

## Examples

``` r
set.seed(1)
d <- data.frame(z = rnorm(300), km = runif(300, 0, 100))
d$x <- d$z + rnorm(300)
d$y <- d$x + rnorm(300)
near_border <- function(reach) spliv_pattern("Near the border", function(d) d$km < reach)
s <- spliv_sensitivity_surface(y ~ x | z, d, delta_grid = seq(0, 1, 0.1),
                               pattern = near_border, pattern_values = c(10, 25, 50, 100))
plot(s, xlab = "Reach of the direct effect (km)")
```
