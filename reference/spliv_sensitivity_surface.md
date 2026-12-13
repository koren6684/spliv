# Two-Dimensional Sensitivity Surface

Computes the confidence interval for a treatment effect over a grid of
two sensitivity parameters, for a contour plot with
[`plot.spliv_surface()`](https://koren6684.github.io/spliv/reference/plot.spliv_surface.md).

## Usage

``` r
spliv_sensitivity_surface(
  formula,
  data,
  method = c("uci", "ltz"),
  delta_grid = seq(0, 0.2, length.out = 41),
  pattern = NULL,
  pattern_values = NULL,
  pattern_label = "Pattern parameter",
  mean_grid = NULL,
  violation_pattern = NULL,
  term = NULL,
  level = 0.95,
  ...
)
```

## Arguments

- formula:

  IV formula `y ~ X | Z`.

- data:

  Data frame.

- method:

  `"uci"` or `"ltz"`.

- delta_grid:

  Values of the violation bound (UCI) or prior SD (LTZ).

- pattern:

  For UCI, a function of one argument returning a
  [`spliv_pattern()`](https://koren6684.github.io/spliv/reference/spliv_pattern.md).

- pattern_values:

  Values passed to `pattern`.

- pattern_label:

  Axis label for `pattern_values`.

- mean_grid:

  For LTZ, values of the prior mean.

- violation_pattern:

  For LTZ, an optional single
  [`spliv_pattern()`](https://koren6684.github.io/spliv/reference/spliv_pattern.md).

- term:

  Coefficient to report. Defaults to the endogenous treatment.

- level:

  Confidence level.

- ...:

  Further arguments to
  [`spliv()`](https://koren6684.github.io/spliv/reference/spliv.md),
  such as `fe`, `vcov`, `cluster`, or `bpe_design`.

## Value

A data frame of class `spliv_surface` with one row per grid point: the
two axis values (`x`, `y`), `conf.low`, `conf.high`, `estimate` (LTZ
only), `bound` (the interval endpoint closest to zero, on the side of
the baseline estimate), and `excludes_zero`. The attribute `frontier`
holds, for each `x`, the exact `y` at which the interval first includes
zero.

## Details

With `method = "uci"`, the axes are the violation bound `delta` and a
parameter of a family of violation patterns, such as how far a spatial
direct effect reaches. `pattern` is a function that takes one value of
the parameter and returns a
[`spliv_pattern()`](https://koren6684.github.io/spliv/reference/spliv_pattern.md).
With `method = "ltz"`, the axes are the prior SD (`delta_grid`) and the
prior mean (`mean_grid`) of the direct effect, with or without a single
`violation_pattern`.

Both work with a `bpe_design` passed through `...`, in which case the
direct effect is the BPE transport violation.

## Examples

``` r
set.seed(1)
n <- 400
d <- data.frame(z = rnorm(n), dist = runif(n, 0, 300))
d$x <- d$z + rnorm(n)
d$y <- 0.6 * d$x + rnorm(n)
decay <- function(h) spliv_pattern(~ exp(-dist / h), name = "Distance decay",
                                   rationale = "Spillovers fade with distance.")
s <- spliv_sensitivity_surface(y ~ x | z, d, method = "uci",
                               delta_grid = seq(0, 0.5, by = 0.05),
                               pattern = decay, pattern_values = c(25, 50, 100, 200),
                               pattern_label = "Decay distance (km)", vcov = "hc1")
head(s)
#>   method term  x    y estimate   conf.low conf.high      bound excludes_zero
#> 1    uci    x 25 0.00       NA 0.44410019 0.6385046 0.44410019          TRUE
#> 2    uci    x 25 0.05       NA 0.37557775 0.7055703 0.37557775          TRUE
#> 3    uci    x 25 0.10       NA 0.30229324 0.7776013 0.30229324          TRUE
#> 4    uci    x 25 0.15       NA 0.22520412 0.8537268 0.22520412          TRUE
#> 5    uci    x 25 0.20       NA 0.14531204 0.9329232 0.14531204          TRUE
#> 6    uci    x 25 0.25       NA 0.06342913 1.0143149 0.06342913          TRUE
attr(s, "frontier")
#>     x         y
#> 1  25 0.2881401
#> 2  50 0.3383197
#> 3 100 0.3882394
#> 4 200 0.4194674
```
