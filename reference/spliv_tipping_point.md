# Extract Tipping-Point Delta from a Sensitivity Path

Returns, for each term, the smallest `delta` at which the interval
includes zero.

## Usage

``` r
spliv_tipping_point(x, type = c("exact", "grid"))
```

## Arguments

- x:

  A `spliv_sensitivity_path` object.

- type:

  `"exact"` (default) or `"grid"`.

## Value

Named numeric vector of tipping-point values, in the units of `delta`.
`0` means the baseline interval already includes zero; `Inf` (exact)
means the direct effect does not move the coefficient; `NA` (grid) means
no zero crossing on the supplied grid. A `message` attribute explains
these cases. Divide by `attr(x, "residual_outcome_sd")` to express the
tipping point as a share of the outcome's residual standard deviation.

## Details

The exact tipping point is solved from the baseline fit. For UCI, the
clustered or robust variance at a fixed direct effect is a quadratic in
that effect, so the union of intervals over `[-delta, delta]` is
attained at the endpoints and the tipping point solves a scalar
equation. For LTZ with a zero-mean prior, the tipping point has the
closed form \\\sqrt{(\hat\beta / z)^2 - SE^2} / \|a\|\\, where \\a\\ is
the shift in \\\hat\beta\\ per unit of `delta`. The grid tipping point
is the first value of the supplied `delta_grid` whose interval includes
zero; it rounds the exact value up to the grid.

## Examples

``` r
set.seed(6)
d <- data.frame(y = rnorm(80), x = rnorm(80), z = rnorm(80))
p <- spliv_sensitivity_path(y ~ x | z, d, method = "uci", delta_grid = c(0, 0.1))
#> Warning: Weak first stage: F = 1.28 for `x` (below 10). UCI and LTZ intervals assume a strong first stage; the Anderson-Rubin test in spliv_ri() does not.
spliv_tipping_point(p)
#> (Intercept)           x 
#>           0           0 
#> attr(,"message")
#>                                (Intercept) 
#> "Baseline interval already includes zero." 
#>                                          x 
#> "Baseline interval already includes zero." 
spliv_tipping_point(p, type = "grid")
#> (Intercept)           x 
#>           0           0 
#> attr(,"message")
#>                                (Intercept) 
#> "Baseline interval already includes zero." 
#>                                          x 
#> "Baseline interval already includes zero." 
```
