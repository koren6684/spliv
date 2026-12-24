# Randomization Inference by Shuffling the Instrument

Tests the treatment effect by re-assigning the instrument under one of
two schemes. With `scheme = "years"`, the instrument a unit received in
period \\t\\ is replaced by the value the same unit received in period
\\\pi(t)\\, for a random permutation \\\pi\\ of periods; whole periods
move together, which keeps each period's spatial pattern and suits
weather and other common shocks. With `scheme = "units"`, each unit's
instrument series is replaced by that of unit \\\pi(i)\\, which suits
instruments assigned to states, districts, or other clusters. `strata`
restricts the permutation to groups of periods or units within which
assignment is exchangeable, such as regions.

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
  fe_engine = c("fixest", "lfe"),
  vcov = c("hc1", "iid", "cluster"),
  cluster = NULL,
  draws = 999,
  beta0 = 0,
  delta = 0,
  violation_pattern = NULL,
  scale_instrument = c("residual_sd", "none"),
  level = 0.95,
  beta_grid = NULL,
  theta_points = 21,
  seed = NULL
)
```

## Arguments

- formula:

  IV formula `y ~ X | Z`. Ordinary exogenous controls must appear on
  both sides, for example `y ~ x + w | z + w`. The outcome may be a
  transformation such as `log(y)`; rows where it is not finite are
  dropped with a message. The instruments follow the outcome equation's
  intercept: `y ~ x - 1 | z` fits no intercept in either equation. A
  control collinear with other controls or the fixed effects is dropped
  with a warning; a treatment or excluded instrument that is collinear,
  or that the fixed effects absorb, is an error.

- data:

  Data frame.

- unit:

  Identifier of the unit that receives the instrument (a cell, district,
  or state), as a one-sided formula or column name. Several rows may
  share a unit and period, for example survey respondents in a state, if
  the instrument is the same for all of them.

- time:

  Period identifier, as a one-sided formula or column name. Required for
  `scheme = "years"`; optional for `scheme = "units"`.

- scheme:

  `"years"` to shuffle periods across all units at once, or `"units"` to
  shuffle units' instrument series.

- strata:

  Optional one-sided formula or column name. The permutation only
  exchanges periods (or units) in the same stratum, so `strata` must be
  constant within each period (or unit).

- fe:

  Optional one-sided formula of fixed effects, such as `~ unit + year`.
  `a^b` adds the interaction of `a` and `b` as one fixed effect, as in
  fixest. Other fixest syntax (varying slopes) is not supported.

- fe_engine:

  FE demeaning engine, one of `"fixest"` or `"lfe"`.

- vcov:

  One of `"iid"`, `"hc1"`, or `"cluster"`, or a
  [`spliv_conley()`](https://koren6684.github.io/spliv/reference/spliv_conley.md)
  specification for Conley spatial and serial standard errors. See
  "Standard errors" in the Details of
  [`spliv()`](https://koren6684.github.io/spliv/reference/spliv.md) for
  the small-sample corrections.

- cluster:

  One-sided formula naming the cluster variable (`~ state`), or a vector
  with one cluster id per row of `data`. Rows with a missing cluster id
  are dropped. Required when `vcov = "cluster"` and ignored, with a
  warning, otherwise. Multiway clustering is not supported.

- draws:

  Number of random permutations. If the number of distinct permutations
  is no larger than `draws`, all are used and the test is exact.

- beta0:

  Null value reported as `p_value`. Default `0`.

- delta:

  Non-negative bound on the direct effect, in the units of
  [`spliv()`](https://koren6684.github.io/spliv/reference/spliv.md)
  (outcome units per residual SD of the instrument, or per unit of a
  `violation_pattern`). Default `0`, the exclusion restriction.

- violation_pattern:

  Optional
  [`spliv_pattern()`](https://koren6684.github.io/spliv/reference/spliv_pattern.md)
  object describing how the direct effect of the instrument may vary
  across observations. If omitted, LTZ/UCI use the uniform direct-effect
  behavior. With `bpe_design`, the pattern shapes the transport
  violation outside the subset.

- scale_instrument:

  One of `"residual_sd"` (default) or `"none"`.

- level:

  Confidence level of the randomization-inference set.

- beta_grid:

  Values of \\\beta_0\\ at which to invert the test. Defaults to 801
  points spanning the 2SLS estimate plus or minus ten standard errors.

- theta_points:

  Number of direct-effect values checked in \\\[-\delta, \delta\]\\ when
  `delta > 0`. The p-value is the largest over these values; because it
  need not be monotone in the direct effect, it is rechecked on a grid
  ten times finer at `beta0` and next to the edges of the set. It
  remains a grid maximum, so the reported p-value can be slightly below
  the supremum over the interval.

- seed:

  Optional seed for the permutations. The global random number state is
  restored afterwards.

## Value

An object of class `spliv_ri` with the p-value at `beta0`, the
randomization-inference set as a data frame of intervals, the p-value
curve over `beta_grid`, and the draws' statistics at `beta0`.

## Details

The statistic is the studentized Anderson-Rubin statistic for \\H_0:
\beta = \beta_0\\, computed with the covariance in `vcov`, which keeps
the test valid under weak instruments and, asymptotically, when only the
weak null holds. With `delta > 0` the test allows a direct effect of the
instrument bounded as in
[`spliv()`](https://koren6684.github.io/spliv/reference/spliv.md) with
`method = "uci"`: a value \\\beta_0\\ is rejected only if it is rejected
for every direct effect in the bound.

Rows whose unit has no instrument value in the period it is assigned are
dropped from that draw. When the instrument is a column of `data`,
values from rows outside the estimation sample are used before dropping.
The randomization-inference set is computed on `beta_grid`; an interval
that reaches the edge of the grid is reported as open on that side.

## Examples

``` r
set.seed(1)
units <- 40; years <- 8
d <- expand.grid(id = seq_len(units), year = seq_len(years))
shock <- rnorm(years)
d$z <- shock[d$year] + rnorm(nrow(d), sd = 0.5)
d$x <- d$z + rnorm(nrow(d))
d$y <- 0.5 * d$x + rnorm(nrow(d))
spliv_ri(y ~ x | z, d, fe = ~ id, unit = ~ id, time = ~ year,
         draws = 199, seed = 2)
#> spliv randomization inference (shuffle periods, 199 draws)
#>   treatment: x   instrument: z   covariance: hc1 
#>   2SLS estimate: 0.5727 
#>   p-value for beta = 0 : 0.005 
#>   95% randomization-inference set: [0.4556, 0.7139] 

# An instrument assigned to states, shuffled across states within regions
st <- data.frame(state = 1:30, region = rep(1:5, each = 6), z = rnorm(30))
p <- st[rep(1:30, each = 20), ]
p$x <- p$z + rnorm(nrow(p))
p$y <- 0.5 * p$x + rnorm(nrow(p))
spliv_ri(y ~ x + factor(region) | z + factor(region), p, unit = ~ state,
         scheme = "units", strata = ~ region, vcov = "cluster",
         cluster = ~ state, draws = 199, seed = 3)
#> spliv randomization inference (shuffle units within 5 strata of region, 199 draws)
#>   treatment: x   instrument: z   covariance: cluster 
#>   2SLS estimate: 0.463 
#>   p-value for beta = 0 : 0.005 
#>   95% randomization-inference set: [0.3121, 0.602] 
```
