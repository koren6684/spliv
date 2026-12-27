# Instrumental-variables estimates when the instrument may affect the outcome directly

Estimates a 2SLS model and shows how the result changes when the
instrument is allowed to have a direct effect on the outcome. The direct
effect can be the same everywhere, or follow a pattern across places and
periods.

## Usage

``` r
spliv(
  formula,
  data,
  fe = NULL,
  vcov = "iid",
  cluster = NULL,
  method = c("uci", "ltz", "ar", "bpe"),
  delta = 0,
  prior = NULL,
  violation_pattern = NULL,
  bpe_design = NULL,
  scale_instrument = c("residual_sd", "none"),
  level = 0.95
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

  `"uci"`, `"ltz"`, `"ar"`, or `"bpe"`.

- delta:

  The size of the direct effect: one number, or one per instrument. For
  `"uci"` and `"ar"`, a matrix with one row per instrument and columns
  for the lower and upper bound allows a range that is not symmetric.

- prior:

  For `"ltz"`, a list with the prior mean `mu` and variance `Omega` of
  the direct effects, instead of `delta`. Single numbers apply to every
  instrument.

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

## Value

An object of class `spliv_fit`, a list that includes

- `estimates`:

  The 2SLS estimate and standard error of each treatment, and the
  interval that allows for the direct effect. For `"ltz"`, the estimate
  and standard error also account for the prior.

- `first_stage`:

  First-stage F statistics.

- `anderson_rubin`:

  For `"ar"`, the `p_value` of the test of no effect, which is the
  largest one across the direct effects, and the confidence `set`. When
  the instrument is weak, the set can be infinite or consist of two
  ranges, and the interval in `estimates` covers both.

- `violation_pattern`:

  The name and `effective_weight` of the pattern: how far it shifts the
  estimate relative to a uniform direct effect of the same average size.

- `bpe`:

  For a BPE design, the first stages inside and outside the subset.

## Details

Four methods are available. The union of confidence intervals (`"uci"`)
reports the widest interval across all direct effects between `-delta`
and `delta`. Local-to-zero inference (`"ltz"`) gives the direct effect a
normal prior with mean zero and standard deviation `delta`, or the prior
in `prior` (both from Conley, Hansen, and Rossi 2012). `"ar"` allows for
the same direct effects as `"uci"`, but is based on the test of Anderson
and Rubin (1949), which does not need a strong first stage. `"bpe"`
estimates the direct effect from a subset of the data; see
[`bpe_design()`](https://koren6684.github.io/spliv/reference/bpe_design.md).

`delta` is the direct effect of a one-standard-deviation change in the
instrument, net of controls and fixed effects, in units of the outcome.
With `delta = 0`, the results are those of 2SLS.

Several instruments each get their own direct effect. Patterns need a
model with one treatment, and `"ar"` one with a single treatment and
instrument.

## References

Anderson, T. W., and Rubin, H. (1949). Estimation of the parameters of a
single equation in a complete system of stochastic equations. *Annals of
Mathematical Statistics*, 20(1), 46–63.

Conley, T. G., Hansen, C. B., and Rossi, P. E. (2012). Plausibly
exogenous. *Review of Economics and Statistics*, 94(1), 260–272.

## Examples

``` r
set.seed(1)
d <- data.frame(unit = rep(1:50, each = 6), year = rep(1:6, 50), z = rnorm(300))
d$x <- d$z + rnorm(300)
d$y <- d$x + rnorm(300)
d$distance <- d$unit / 50

spliv(y ~ x | z, d, fe = ~ unit + year, vcov = "cluster", cluster = ~ unit, delta = 0.1)
#> 2SLS with UCI intervals (300 observations, clustered standard errors)
#>   Direct effect: 0.1 per standard deviation of the instrument
#>   First-stage F: 211.1
#> 
#>  term estimate std.error conf.low conf.high
#>     x    1.062   0.06934   0.8195     1.311

remote <- spliv_pattern("Remote units", ~ distance)
spliv(y ~ x | z, d, fe = ~ unit + year, delta = 0.1, violation_pattern = remote)
#> 2SLS with UCI intervals (300 observations, iid standard errors)
#>   Direct effect: 0.1 per standard deviation of the instrument
#>   Pattern: Remote units, effective weight 1.07
#>   First-stage F: 229
#> 
#>  term estimate std.error conf.low conf.high
#>     x    1.062   0.07078   0.8066      1.32
spliv(y ~ x | z, d, fe = ~ unit + year, method = "ar", delta = 0.1, violation_pattern = remote)
#> 2SLS with Anderson-Rubin intervals (300 observations, iid standard errors)
#>   Direct effect: 0.1 per standard deviation of the instrument
#>   Pattern: Remote units, effective weight 1.07
#>   First-stage F: 229
#> 
#>  term estimate std.error conf.low conf.high
#>     x    1.062   0.07078   0.8045     1.324
#> 
#>   Anderson-Rubin p-value for no effect: 1.277e-22
```
