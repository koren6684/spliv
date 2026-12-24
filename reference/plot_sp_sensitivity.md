# Plot Patterned Sensitivity Output or a Fitted Object

Deprecated in spliv 0.3.0 and scheduled for removal in the next release.
Use [`plot()`](https://rdrr.io/r/graphics/plot.default.html) on a fit or
sensitivity path instead.

## Usage

``` r
plot_sp_sensitivity(
  df_plot,
  term = NULL,
  ylab = "Effect (beta)",
  main = "Plausibly Exogenous IV Sensitivity",
  ...
)
```

## Arguments

- df_plot:

  Data frame returned by a sensitivity helper or a `spliv_fit` object.

- term:

  Optional term to plot when `df_plot` is a sensitivity-path object. If
  omitted, the first term is plotted (with a warning for multiple
  terms).

- ylab:

  Y-axis label.

- main:

  Plot title.

- ...:

  Additional graphics arguments forwarded to the sensitivity-path
  plotting method; ignored for fitted objects and ordinary data frames.

## Value

Invisibly returns the plotted input.

## Examples

``` r
set.seed(7)
d <- data.frame(y = rnorm(80), x = rnorm(80), z = rnorm(80))
p <- spliv_sensitivity_path(y ~ x | z, d, method = "uci", delta_grid = c(0, 0.1))
#> Warning: Weak first stage: F = 0.115 for `x` (below 10). UCI and LTZ intervals assume a strong first stage; the Anderson-Rubin test in spliv_ri() does not.
plot_sp_sensitivity(p, term = "x")
#> Warning: `plot_sp_sensitivity()` is deprecated as of spliv 0.3.0 and will be removed in the next release. Use `plot()` instead.
```
