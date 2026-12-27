# Randomization inference that shuffles the instrument

Tests a value of the treatment effect by reassigning the instrument
across periods or across units and comparing the Anderson-Rubin
statistic with its distribution under these reassignments. The test does
not need a strong first stage or a large number of clusters.

## Usage

``` r
spliv_ri(
  formula,
  data,
  unit,
  time = NULL,
  scheme = c("years", "units"),
  strata = NULL,
  fe = NULL,
  vcov = "hc1",
  cluster = NULL,
  draws = 999,
  beta0 = 0,
  delta = 0,
  violation_pattern = NULL,
  scale_instrument = c("residual_sd", "none"),
  level = 0.95,
  seed = NULL
)
```

## Arguments

- formula:

  `y ~ x + w | z + w`, where `x` is the treatment, `z` the instrument,
  and `w` the controls, which belong on both sides.

- data:

  A data frame.

- unit, time:

  The unit and period, as column names or one-sided formulas. `time` can
  be left out for a cross section with `scheme = "units"`.

- scheme:

  Shuffle `"years"` or `"units"`?

- strata:

  Optional. Shuffle only within the groups of this variable, as a column
  name or one-sided formula.

- fe:

  Fixed effects, as a one-sided formula such as `~ unit + year`. `a^b`
  is the interaction of `a` and `b`.

- vcov:

  Standard errors: `"iid"`, `"hc1"`, `"cluster"`, or the result of
  [`spliv_conley()`](https://koren6684.github.io/spliv/reference/spliv_conley.md).

- cluster:

  For `vcov = "cluster"`, a one-sided formula such as `~ unit` or a
  vector with one value per row.

- draws:

  Number of random reassignments.

- beta0:

  The effect to test.

- delta:

  The size of the direct effect; see
  [`spliv()`](https://koren6684.github.io/spliv/reference/spliv.md).

- violation_pattern:

  A
  [`spliv_pattern()`](https://koren6684.github.io/spliv/reference/spliv_pattern.md)
  or
  [`spliv_spillover()`](https://koren6684.github.io/spliv/reference/spliv_spillover.md).
  Without one, the direct effect is the same everywhere.

- scale_instrument:

  `"residual_sd"`, the default, or `"none"` to express `delta` per unit
  of the instrument.

- level:

  Confidence level.

- seed:

  Optional seed for the random number generator.

## Value

An object of class `spliv_ri`, a list that includes the 2SLS `estimate`,
the `p_value` for `beta0`, and `ri_set`, the values of the treatment
effect that the test does not reject. An infinite end means that the set
continues beyond 10 standard errors from the estimate.

## Details

With `scheme = "years"`, all units receive their own instrument from
another period, and whole periods move together. This keeps the spatial
pattern of each period and suits weather and other shocks that many
places share. With `scheme = "units"`, each unit receives the instrument
series of another unit. If there are no more than `draws` possible
reassignments, all of them are used.

With `delta > 0`, the p-value is the largest one across all direct
effects between `-delta` and `delta`.

## Examples

``` r
set.seed(1)
d <- expand.grid(unit = 1:30, year = 1:10)
d$z <- rnorm(10)[d$year] + rnorm(300)
d$x <- d$z + rnorm(300)
d$y <- d$x + rnorm(300)
spliv_ri(y ~ x | z, d, unit = ~ unit, time = ~ year, fe = ~ unit, draws = 199, seed = 1)
#> Randomization inference, shuffling years (199 draws)
#>   2SLS estimate for x: 1.052
#>   p-value for an effect of 0: 0.005
#>   95% set: [0.9487, 1.153]
```
