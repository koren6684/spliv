# Conley Spatial and Serial Covariance

Specifies Conley standard errors for
[`spliv()`](https://koren6684.github.io/spliv/reference/spliv.md),
[`spliv_sensitivity_path()`](https://koren6684.github.io/spliv/reference/spliv_sensitivity_path.md),
[`spliv_sensitivity_surface()`](https://koren6684.github.io/spliv/reference/spliv_sensitivity_surface.md),
and
[`spliv_ri()`](https://koren6684.github.io/spliv/reference/spliv_ri.md).
Scores are allowed to be correlated across observations in the same
period that lie within `cutoff` kilometers of each other and, when
`lag > 0`, within the same unit across up to `lag` periods.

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

  Latitude and longitude in decimal degrees, as one-sided formulas
  (`~ lat`) or column names. With `distance = "euclidean"`, these are
  projected coordinates (northing and easting) in kilometers.

- cutoff:

  Distance cutoff in kilometers.

- kernel:

  Spatial kernel: `"bartlett"` (default; weight `1 - d / cutoff`) or
  `"uniform"` (weight 1 within the cutoff). The uniform kernel more
  often gives a covariance matrix that is not positive semidefinite,
  which spliv then repairs. The default was `"uniform"` before spliv
  0.3.2.

- unit, time:

  Unit and period identifiers, as one-sided formulas or column names.
  `time` defines the periods within which spatial correlation is
  allowed; without it, the data are treated as one cross section. `time`
  must be numeric (for example a year) or a `Date` when `lag > 0`.

- lag:

  Number of periods of serial correlation within a unit, with Bartlett
  weights. `0` allows none.

- distance:

  `"haversine"` (great-circle distance on a sphere of radius 6371 km) or
  `"euclidean"`.

## Value

An object of class `spliv_conley`, passed as `vcov`.

## Details

No small-sample correction is applied. A Conley covariance matrix need
not be positive semidefinite in finite samples, especially with the
uniform kernel. When the coefficient covariance is not, its negative
eigenvalues are set to zero and
[`spliv()`](https://koren6684.github.io/spliv/reference/spliv.md) warns.
UCI bounds use the same repair at every value of the direct effect, so
UCI at `delta = 0` equals LTZ at a zero prior; when the joint score
covariance is not positive semidefinite, the bounds are found on a dense
grid rather than at the corners of the violation range.

## References

Conley, T. G. (1999). GMM estimation with cross sectional dependence.
*Journal of Econometrics*, 92(1), 1-45.

Hsiang, S. M. (2010). Temperatures and cyclones strongly associated with
economic production in the Caribbean and Central America. *Proceedings
of the National Academy of Sciences*, 107(35), 15367-15372.

## Examples

``` r
cv <- spliv_conley(~ lat, ~ lon, cutoff = 500, unit = ~ id, time = ~ year, lag = 2)
cv
#> Conley covariance: bartlett kernel, 500 km cutoff, haversine distance
#>   coordinates: lat / lon ; periods: year 
#>   serial correlation within id up to 2 periods (Bartlett)
```
