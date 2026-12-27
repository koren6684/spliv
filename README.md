# spliv

[![R-CMD-check](https://github.com/koren6684/spliv/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/koren6684/spliv/actions/workflows/R-CMD-check.yaml)

Instrumental-variables estimates assume that the instrument affects the outcome
only through the treatment. `spliv` shows how a result changes when the
instrument is also allowed to have a direct effect on the outcome, and how large
this effect must be to overturn the result. The direct effect can be the same
for all observations, larger in some places or periods than in others, or come
from nearby places.

## Installation

```r
install.packages("spliv")                    # CRAN
remotes::install_github("koren6684/spliv")   # development version
```

## Example

The data are simulated: 100 districts over 10 years, where rainfall (`z`) is an
instrument for income (`x`) and varies more in the north.

```r
library(spliv)

set.seed(42)
d <- expand.grid(district = 1:100, year = 2001:2010)
d$north <- d$district > 70
d$z <- rnorm(1000, sd = ifelse(d$north, 2, 1))
shock <- rnorm(1000)
d$x <- d$z + shock + rnorm(1000)
d$y <- 0.5 * d$x + shock + rnorm(1000)
```

How large must a direct effect be to overturn the result, if it is the same
everywhere, and if it is confined to the north?

```r
path <- function(pattern = NULL) {
  spliv_sensitivity_path(y ~ x | z, d, fe = ~ district + year,
                         vcov = "cluster", cluster = ~ district,
                         violation_pattern = pattern)
}
everywhere <- path()
north <- path(spliv_pattern("North", ~ north))

spliv_tipping_point(everywhere)
#>         x 
#> 0.5315394 
spliv_tipping_point(north)
#>         x 
#> 0.2337089 
north$effective_weight[1]
#> [1] 2.122645
```

`delta` is the average direct effect of a one-standard-deviation change in the
instrument. The *effective weight* says how far a violation that follows the
pattern shifts the estimate, compared with a violation of the same average size
that is spread evenly. A violation in the north has a weight of 2.1, and hence
overturns the result at a smaller average size. The weight does not depend on the
outcome, so it can be calculated at the beginning of a study.

## Functions

| | |
|---|---|
| `spliv()` | 2SLS estimates and intervals that allow for a direct effect |
| `spliv_pattern()` | Direct effects that differ between places or periods |
| `spliv_spillover()` | Direct effects that come from nearby places |
| `spliv_sensitivity_path()`, `spliv_tipping_point()` | Results for a range of direct effects, and the one that overturns the result |
| `spliv_sensitivity_surface()` | The same for two features of the direct effect at once |
| `spliv_conley()` | Standard errors that allow for spatial and serial correlation |
| `spliv_ri()` | Randomization inference that shuffles the instrument |
| `bpe_design()` | Estimates of the direct effect from a subset of the data |

See `vignette("getting-started", package = "spliv")` for more.

## References

Conley, T. G., Hansen, C. B., and Rossi, P. E. (2012). Plausibly exogenous.
*Review of Economics and Statistics*, 94(1), 260-272.
