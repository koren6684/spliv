# Conley standard errors

Allows the errors of nearby observations to be correlated: observations
in the same period that are less than `cutoff` kilometers apart (Conley
1999), and, with `lag`, observations of the same unit up to `lag`
periods apart (Hsiang 2010). Pass the result to the `vcov` argument of
[`spliv()`](https://koren6684.github.io/spliv/reference/spliv.md).

## Usage

``` r
spliv_conley(
  lat,
  lon,
  cutoff,
  kernel = c("bartlett", "uniform"),
  unit = NULL,
  time = NULL,
  lag = 0,
  distance = c("haversine", "euclidean")
)
```

## Arguments

- lat, lon:

  Coordinates, as column names or one-sided formulas. Decimal degrees,
  unless `distance = "euclidean"`.

- cutoff:

  Distance in kilometers beyond which errors are independent, or in the
  units of the coordinates if `distance = "euclidean"`.

- kernel:

  `"bartlett"` weights fall linearly to zero at the cutoff; `"uniform"`
  gives every pair within the cutoff the same weight.

- unit, time:

  The unit and period, as column names or one-sided formulas. Without
  `time`, the data are treated as one cross section.

- lag:

  Number of periods over which the errors of a unit are correlated, with
  weights that fall linearly. `Inf` gives all periods of a unit the same
  weight, as when errors are clustered by unit.

- distance:

  `"haversine"` or `"euclidean"`.

## Value

An object of class `spliv_conley`.

## References

Conley, T. G. (1999). GMM estimation with cross sectional dependence.
*Journal of Econometrics*, 92(1), 1–45.

Hsiang, S. M. (2010). Temperatures and cyclones strongly associated with
economic production in the Caribbean and Central America. *Proceedings
of the National Academy of Sciences*, 107(35), 15367–15372.

## Examples

``` r
spliv_conley(~ lat, ~ lon, cutoff = 500, unit = ~ cell, time = ~ year, lag = 2)
#> Conley standard errors: bartlett kernel, cutoff 500 km, 2 lags
```
