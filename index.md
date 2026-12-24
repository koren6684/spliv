# spliv

[![R-CMD-check](https://github.com/koren6684/spliv/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/koren6684/spliv/actions/workflows/R-CMD-check.yaml)
[![Lifecycle:
experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)

`spliv` provides sensitivity analysis for instrumental-variables (IV)
designs when exclusion may fail in structured ways. It supports uniform
uncertainty intervals, researcher-specified direct-effect patterns,
sensitivity paths and tipping points, and confirmatory Beyond Plausibly
Exogenous (BPE) designs based on a pre-specified instrument-inactive
subset. The package does not search for an unrestricted direct-effect
field: patterns and BPE designs must be justified by the researcher.

## Installation

Install the released package from CRAN:

``` r

install.packages("spliv")
```

Install the development version from GitHub when you need unreleased
changes:

``` r

remotes::install_github("koren6684/spliv")
```

## A small synthetic example

The examples below are self-contained and use no empirical or restricted
data.

``` r

library(spliv)

set.seed(42)
n <- 240
z <- rnorm(n)
w <- rnorm(n)
exposure <- pnorm(w)
inactive <- seq_len(n) <= n / 2
x <- ifelse(inactive, 0, 1) * z + 0.4 * w + rnorm(n)
y <- 1.2 * x + 0.25 * w + 0.15 * exposure * z + rnorm(n)

d <- data.frame(y, x, z, w, exposure, inactive)
f <- y ~ x + w | z + w
```

### Baseline IV estimate

With no method or bound supplied,
[`spliv()`](https://koren6684.github.io/spliv/reference/spliv.md) uses
UCI at `delta = 0` and reproduces the conventional IV confidence
interval under strict exclusion.

``` r

baseline <- spliv(
  f,
  d,
  vcov = "hc1"
)

baseline$estimates
```

### Uniform UCI sensitivity

Union-of-confidence-intervals (UCI) sensitivity allows the excluded
instrument’s direct effect to vary over a bounded interval. On the
default scale, `delta` is an outcome-unit direct effect for a
one-residual-SD shift in the instrument. With several excluded
instruments, `delta` relaxes each of them.

``` r

uniform <- spliv(
  f,
  d,
  method = "uci",
  delta = 0.20,
  vcov = "hc1",
  grid = list(steps = 11)
)

uniform$estimates
```

### Patterned UCI and LTZ sensitivity

Use a theory-motivated
[`spliv_pattern()`](https://koren6684.github.io/spliv/reference/spliv_pattern.md)
to allow the possible direct effect to vary with an observed exposure.
The package supports both bounded UCI and local-to-zero (LTZ)
sensitivity.

Every patterned fit reports the pattern’s effective weight: how much the
pattern moves the estimate relative to a uniform direct effect of the
same `delta`. With one instrument, a pattern with effective weight `w`
moves the estimate as much as a uniform direct effect of `w * delta`, so
patterned tipping points are close to the uniform tipping point divided
by `w` (the standard errors differ, so the intervals are not identical).
Under the default `normalize = "mean_abs"`, `delta` is the average
direct effect; under `normalize = "max_abs"`, it is the direct effect
where the pattern peaks and `w` can be small; `normalize = "effective"`
sets `w = 1`.

``` r

pattern <- spliv_pattern(
  name = "Exposure pattern",
  pattern = ~ exposure,
  rationale = "The alternative channel is expected to be stronger at higher exposure.",
  variables_used = "exposure",
  pattern_type = "theory_defined",
  normalize = "mean_abs"
)

patterned_uci <- spliv(
  f,
  d,
  method = "uci",
  delta = 0.20,
  vcov = "hc1",
  violation_pattern = pattern,
  grid = list(steps = 11)
)

patterned_ltz <- spliv(
  f,
  d,
  method = "ltz",
  delta = 0.20,
  vcov = "hc1",
  violation_pattern = pattern
)

patterned_uci$estimates
patterned_ltz$estimates
```

### Sensitivity paths and tipping points

Sensitivity paths report how the estimated interval changes over a
pre-specified range of direct-effect magnitudes. The tipping point is
the smallest direct effect at which the interval includes zero.
[`spliv_tipping_point()`](https://koren6684.github.io/spliv/reference/spliv_tipping_point.md)
solves for it exactly; `type = "grid"` returns the first grid value
instead. Divide by `attr(path, "residual_outcome_sd")` to report it as a
share of the outcome’s residual standard deviation.

``` r

path <- spliv_sensitivity_path(
  f,
  d,
  method = "uci",
  delta_grid = seq(0, 0.30, by = 0.05),
  vcov = "hc1",
  violation_pattern = pattern
)

head(path)
spliv_tipping_point(path)
plot(path, term = "x")
```

### Two-dimensional sensitivity surfaces

[`spliv_sensitivity_surface()`](https://koren6684.github.io/spliv/reference/spliv_sensitivity_surface.md)
computes the interval over two sensitivity parameters at once. With UCI,
the axes are `delta` and a parameter of a family of violation patterns,
such as how sharply the direct effect rises with exposure or how far a
spatial spillover reaches. With LTZ, the axes are the prior mean and SD
of the direct effect.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
interval bound nearest zero, with the exact frontier where the interval
first includes zero, as a ggplot object when ggplot2 is installed.

``` r

steepness <- function(k) spliv_pattern(
  ~ exposure^k,
  name = "Exposure pattern",
  rationale = "The alternative channel is stronger at higher exposure."
)

surface <- spliv_sensitivity_surface(
  f, d,
  method = "uci",
  delta_grid = seq(0, 0.6, by = 0.02),
  pattern = steepness,
  pattern_values = c(0.5, 1, 2, 4),
  pattern_label = "Exponent on exposure",
  vcov = "hc1"
)
attr(surface, "frontier")
plot(surface)
```

### Conley standard errors and randomization inference

For spatial panels,
[`spliv_conley()`](https://koren6684.github.io/spliv/reference/spliv_conley.md)
allows scores to be correlated across units within a distance cutoff in
the same period and within a unit across periods (Conley 1999; Hsiang
2010). It can be passed as `vcov` to
[`spliv()`](https://koren6684.github.io/spliv/reference/spliv.md),
[`spliv_sensitivity_path()`](https://koren6684.github.io/spliv/reference/spliv_sensitivity_path.md),
[`spliv_sensitivity_surface()`](https://koren6684.github.io/spliv/reference/spliv_sensitivity_surface.md),
and
[`spliv_ri()`](https://koren6684.github.io/spliv/reference/spliv_ri.md).
[`spliv()`](https://koren6684.github.io/spliv/reference/spliv.md) and
the sensitivity functions accept it with BPE designs;
[`spliv_ri()`](https://koren6684.github.io/spliv/reference/spliv_ri.md)
does not support BPE designs.

[`spliv_ri()`](https://koren6684.github.io/spliv/reference/spliv_ri.md)
tests the treatment effect by shuffling the instrument: whole years
across all units (`scheme = "years"`), which keeps each year’s spatial
pattern, or units’ instrument series across units (`scheme = "units"`),
for instruments assigned to states or other clusters. `strata` keeps the
shuffle within groups such as regions. The statistic is the studentized
Anderson-Rubin statistic, so the test does not depend on instrument
strength, and `delta` allows a bounded direct effect as in UCI.

``` r

set.seed(7)
cells <- data.frame(id = 1:150, lat = runif(150, -5, 5), lon = runif(150, 30, 40))
p <- merge(cells, data.frame(year = 2001:2010))
shock <- rnorm(10)
p$z <- shock[p$year - 2000] * (1 + 0.5 * cos(p$lat)) + rnorm(nrow(p), sd = 0.5)
p$x <- 0.8 * p$z + rnorm(nrow(p))
p$y <- 0.5 * p$x + rnorm(nrow(p))

cv <- spliv_conley(~ lat, ~ lon, cutoff = 300, unit = ~ id, time = ~ year, lag = 2)
spliv(y ~ x | z, p, fe = ~ id + year, vcov = cv, method = "ltz", delta = 0)$estimates

spliv_ri(y ~ x | z, p, unit = ~ id, time = ~ year, fe = ~ id + year,
         vcov = cv, draws = 499, seed = 1)
```

### Confirmatory BPE

A Beyond Plausibly Exogenous (BPE) design uses a pre-specified,
outcome-independent subset where theory says the instrument should not
move the treatment.
[`spliv()`](https://koren6684.github.io/spliv/reference/spliv.md) fits
it as one model: the instrument enters the outcome equation as a
control, its interaction with membership outside the subset is the
excluded instrument, and the treatment effect is identified by the
difference between the subset’s first stage and the rest of the
sample’s. The subset’s first stage does not have to be zero. The
identifying assumption is transport: the instrument’s direct effect is
the same inside and outside the subset. When the subset’s first stage is
not zero, it also assumes the treatment effect is the same inside and
outside the subset. By default, fixed effects, controls, and the
intercept are estimated separately inside and outside the subset
(`bpe_nuisance = "by_subset"`).

``` r

design <- bpe_design(
  name = "Theory-defined inactive subset",
  subset = ~ inactive,
  rationale = "The treatment channel is absent in the inactive subset.",
  variables_used = "inactive",
  subset_type = "theory_defined",
  pre_specified = TRUE,
  transportability_rationale = "The instrument's direct effect is the same in both subsets."
)

# The example data have 120 observations per subset; the default floor is 200.
bpe_fit <- spliv(f, d, method = "bpe", bpe_design = design, vcov = "hc1",
                 bpe_min_n_S = 100)
bpe_fit
```

The printed fit reports the first stage inside and outside the subset,
the F statistic for their difference, and an Anderson-Rubin interval for
the treatment effect that stays valid when the difference is weak (it
can be unbounded). Eligibility depends on the design record, subset
sizes, cluster counts, and residual instrument variation, not on the F
statistic.
[`bpe_validate_design()`](https://koren6684.github.io/spliv/reference/bpe_validate_design.md)
returns the same diagnostics without the final fit.

To bound violations of transport, pass the design to UCI or LTZ. `delta`
then bounds how much larger the direct effect may be outside the subset
than inside it, per residual SD of the instrument; a `violation_pattern`
shapes that difference and is normalized among units outside the subset.
Paths and tipping points work the same way:

``` r

transport <- spliv_sensitivity_path(f, d, method = "uci", bpe_design = design,
                                    delta_grid = seq(0, 0.5, by = 0.05),
                                    vcov = "hc1", bpe_min_n_S = 100)
spliv_tipping_point(transport)
```

[`bpe_explore_subsets()`](https://koren6684.github.io/spliv/reference/bpe_explore_subsets.md)
is an exploratory diagnostic. Searching across subgroups and reporting
the first passing rule is **not** confirmatory BPE; confirmatory BPE
requires a pre-specified
[`bpe_design()`](https://koren6684.github.io/spliv/reference/bpe_design.md)
with a substantive rationale and transportability statement.

## Advanced low-level interface

Advanced users needing lower-level controls can consult the online
reference documentation. Ordinary analyses should normally use the
canonical workflow shown above.

## Further resources

- Package website: <https://koren6684.github.io/spliv/>
- Reproducibility repository:
  <https://github.com/koren6684/spliv-reproducibility>
- Citation information: run `citation("spliv")` after installation.
