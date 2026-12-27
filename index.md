# spliv

Sensitivity analysis for instrumental variables in panels of places and
periods.

## Overview

Instrumental-variables estimates assume that the instrument affects the
outcome only through the treatment. `spliv` shows how a result changes
when the instrument may also affect the outcome directly, and how large
this direct effect must be to overturn the result. The direct effect can
be

- the same for all observations, as in Conley, Hansen, and Rossi (2012),
- larger in some places or periods than in others, or
- the result of a spillover from nearby places.

The *effective weight* compares these cases. It states how far a
violation in a given location shifts the estimate, relative to a
violation of the same average size that is spread evenly. It does not
depend on the outcome, so it can be calculated at the beginning of a
study.

## Installation

``` r

# From CRAN
install.packages("spliv")

# Development version
# install.packages("remotes")
remotes::install_github("koren6684/spliv")
```

## Usage

The data are simulated: 100 districts over 10 years, where rainfall
(`z`) is an instrument for income (`x`) and varies more in the north.

``` r

library(spliv)

set.seed(42)
d <- expand.grid(district = 1:100, year = 2001:2010)
d$north <- d$district > 70
d$z <- rnorm(1000, sd = ifelse(d$north, 2, 1))
shock <- rnorm(1000)
d$x <- d$z + shock + rnorm(1000)
d$y <- 0.5 * d$x + shock + rnorm(1000)
```

How large must a direct effect be to overturn the result, if it is the
same everywhere, and if it is confined to the north?

``` r

path <- function(pattern = NULL) {
  spliv_sensitivity_path(y ~ x | z, d, fe = ~ district + year,
                         vcov = "cluster", cluster = ~ district,
                         violation_pattern = pattern)
}
north <- spliv_pattern("North", ~ north)

spliv_tipping_point(path())
#>         x 
#> 0.5315394 

spliv_tipping_point(path(north))
#>         x 
#> 0.2337089 
```

A violation in the north has an effective weight of 2.1 and overturns
the result at a smaller average size. `delta` is this average size: the
direct effect of a one-standard-deviation change in the instrument.

`method = "ar"` allows for the same direct effects, but uses the
Anderson-Rubin test, which remains valid when the instrument is weak.

``` r

spliv(y ~ x | z, d, fe = ~ district + year, vcov = "cluster", cluster = ~ district,
      method = "ar", delta = 0.1, violation_pattern = north)
#> 2SLS with Anderson-Rubin intervals (1000 observations, clustered standard errors)
#>   Direct effect: 0.1 per standard deviation of the instrument
#>   Pattern: North, effective weight 2.123
#>   First-stage F: 709.5
#>
#>  term estimate std.error conf.low conf.high
#>     x   0.5069      0.04   0.2439    0.7382
#>
#>   Anderson-Rubin p-value for no effect: 2.151e-09
```

See
[`vignette("getting-started", package = "spliv")`](https://koren6684.github.io/spliv/articles/getting-started.md)
for spillovers, Conley standard errors, randomization inference, and
estimates of the direct effect.

## Functions

| Function | Purpose |
|----|----|
| [`spliv()`](https://koren6684.github.io/spliv/reference/spliv.md) | Estimates and intervals that allow for a direct effect |
| [`spliv_pattern()`](https://koren6684.github.io/spliv/reference/spliv_pattern.md) | Direct effects that differ between places or periods |
| [`spliv_spillover()`](https://koren6684.github.io/spliv/reference/spliv_spillover.md) | Direct effects that come from nearby places |
| [`spliv_sensitivity_path()`](https://koren6684.github.io/spliv/reference/spliv_sensitivity_path.md) | Intervals for a range of direct effects |
| [`spliv_tipping_point()`](https://koren6684.github.io/spliv/reference/spliv_tipping_point.md) | The direct effect that overturns the result |
| [`spliv_sensitivity_surface()`](https://koren6684.github.io/spliv/reference/spliv_sensitivity_surface.md) | Results for two features of the direct effect at once |
| [`spliv_conley()`](https://koren6684.github.io/spliv/reference/spliv_conley.md) | Standard errors that allow for spatial and serial correlation |
| [`spliv_ri()`](https://koren6684.github.io/spliv/reference/spliv_ri.md) | Randomization inference that shuffles the instrument |
| [`bpe_design()`](https://koren6684.github.io/spliv/reference/bpe_design.md) | Estimates of the direct effect from a subset of the data |

## Getting help

Please report problems at <https://github.com/koren6684/spliv/issues>.
To cite the package, see `citation("spliv")`.

## References

Anderson, T. W., and Rubin, H. (1949). Estimation of the parameters of a
single equation in a complete system of stochastic equations. *Annals of
Mathematical Statistics*, 20(1), 46-63.

Conley, T. G., Hansen, C. B., and Rossi, P. E. (2012). Plausibly
exogenous. *Review of Economics and Statistics*, 94(1), 260-272.

van Kippersluis, H., and Rietveld, C. A. (2018). Beyond plausibly
exogenous. *The Econometrics Journal*, 21(3), 316-331.

## License

GPL-3
