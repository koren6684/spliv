# Spillovers of the instrument from nearby places

Describes a violation of the exclusion restriction in which the
instrument affects the outcome in other places: a drought in one
district, for example, that leads to conflict in the next. Pass the
result to the `violation_pattern` argument of
[`spliv()`](https://koren6684.github.io/spliv/reference/spliv.md),
[`spliv_sensitivity_path()`](https://koren6684.github.io/spliv/reference/spliv_sensitivity_path.md)
or
[`spliv_ri()`](https://koren6684.github.io/spliv/reference/spliv_ri.md).

## Usage

``` r
spliv_spillover(
  lat = NULL,
  lon = NULL,
  cutoff = NULL,
  time = NULL,
  weights = NULL,
  unit = NULL,
  received = NULL,
  average = TRUE,
  name = "Spillover",
  distance = c("haversine", "euclidean")
)
```

## Arguments

- lat, lon:

  Coordinates, as column names or one-sided formulas. Decimal degrees,
  unless `distance = "euclidean"`.

- cutoff:

  Places up to this distance from each other are exposed to each other,
  in kilometers, or in the units of the coordinates if
  `distance = "euclidean"`.

- time:

  The period, as a column name or one-sided formula. Leave it out for a
  single cross section.

- weights:

  Instead of a distance, a square matrix whose entry in row i and column
  j is the exposure of place i to place j. Its row names must match the
  values of `unit`.

- unit:

  The place, as a column name or one-sided formula. Needed with
  `weights`.

- received:

  Optional. A
  [`spliv_pattern()`](https://koren6684.github.io/spliv/reference/spliv_pattern.md),
  or a one-sided formula, that states where the spillover is received.

- average:

  Divide by the total exposure of each place? If `FALSE`, the direct
  effect grows with the number of exposed places.

- name:

  A short name.

- distance:

  `"haversine"` or `"euclidean"`.

## Value

An object of class `spliv_spillover`.

## Details

For each observation, the function averages the instrument, net of
controls and fixed effects, over the places it is exposed to in the same
period. `delta` is then the direct effect of a one-standard-deviation
change in the instrument in all of these places. With one instrument and
a spillover that is received everywhere, the effective weight equals
Moran's I of the instrument. A spillover does not bias the estimate if
the instrument varies independently between places that affect each
other.

Which places affect each other should reflect the channel through which
the spillover operates. If theory gives no clear answer, report the
results for several distances.

## Examples

``` r
nearby <- spliv_spillover(~ lat, ~ lon, cutoff = 100, time = ~ year)
in_sahel <- spliv_spillover(~ lat, ~ lon, cutoff = 100, time = ~ year,
                            received = ~ region == "Sahel")
```
