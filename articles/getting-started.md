# Getting started with spliv

This vignette uses simulated data on 100 districts over 10 years.
Rainfall (`z`) is an instrument for income (`x`), and conflict (`y`) is
the outcome. Rainfall varies more in the north.

``` r

library(spliv)

set.seed(42)
d <- expand.grid(district = 1:100, year = 2001:2010)
d$lat <- runif(100, 5, 15)[d$district]
d$lon <- runif(100, 0, 20)[d$district]
d$north <- d$lat > 12

# Rainfall is similar in nearby districts
km <- as.matrix(dist(d[1:100, c("lat", "lon")])) * 111
rain <- t(chol(exp(-km / 300))) %*% matrix(rnorm(1000), 100)
d$z <- as.vector(rain) * ifelse(d$north, 2, 1)

shock <- rnorm(1000)
d$x <- d$z + shock + rnorm(1000)
d$y <- 0.5 * d$x + shock + rnorm(1000)
```

## 2SLS and a uniform direct effect

The formula lists the treatment and controls to the left of `|`, and the
instrument and controls to the right. Without `delta`, the result is
that of 2SLS.

``` r

spliv(y ~ x | z, d, fe = ~ district + year, vcov = "cluster", cluster = ~ district)
#> 2SLS with UCI intervals (1000 observations, clustered standard errors)
#>   First-stage F: 669.2
#> 
#>  term estimate std.error conf.low conf.high
#>     x   0.5061   0.03886     0.43    0.5823
```

With `delta`, the interval allows for a direct effect of up to this size
in either direction. `delta` is the direct effect of a
one-standard-deviation change in the instrument, net of the fixed
effects and controls.

``` r

spliv(y ~ x | z, d, fe = ~ district + year, vcov = "cluster", cluster = ~ district,
      delta = 0.1)
#> 2SLS with UCI intervals (1000 observations, clustered standard errors)
#>   Direct effect: 0.1 per standard deviation of the instrument
#>   First-stage F: 669.2
#> 
#>  term estimate std.error conf.low conf.high
#>     x   0.5061   0.03886   0.3452    0.6603
```

## Direct effects that differ between places

A pattern states where or when the direct effect is larger. By default
it is scaled so that `delta` is the average direct effect, and patterns
can be compared with each other.

``` r

north <- spliv_pattern("North", ~ north)
fit <- spliv(y ~ x | z, d, fe = ~ district + year, vcov = "cluster", cluster = ~ district,
             delta = 0.1, violation_pattern = north)
fit
#> 2SLS with UCI intervals (1000 observations, clustered standard errors)
#>   Direct effect: 0.1 per standard deviation of the instrument
#>   Pattern: North, effective weight 1.943
#>   First-stage F: 669.2
#> 
#>  term estimate std.error conf.low conf.high
#>     x   0.5061   0.03886    0.263    0.7392
```

The effective weight compares the shift in the estimate with that of a
direct effect of the same average size that is spread evenly. For a
zone, it equals the zone’s share of the variation in the instrument
divided by its share of the observations.

## The direct effect that overturns the result

``` r

path <- spliv_sensitivity_path(y ~ x | z, d, fe = ~ district + year,
                               vcov = "cluster", cluster = ~ district,
                               delta_grid = seq(0, 1, by = 0.05), violation_pattern = north)
spliv_tipping_point(path)
#>         x 
#> 0.2509907
plot(path)
```

![](getting-started_files/figure-html/path-1.png)

To report the tipping point as a share of the variation in the outcome,
divide it by `attr(path, "residual_outcome_sd")`.

## Weak instruments

The intervals above assume a strong first stage. `method = "ar"` allows
for the same direct effects, but is based on the test of Anderson and
Rubin (1949), which does not. The p-value is the largest one across the
direct effects.

``` r

spliv(y ~ x | z, d, fe = ~ district + year, vcov = "cluster", cluster = ~ district,
      method = "ar", delta = 0.1, violation_pattern = north)
#> 2SLS with Anderson-Rubin intervals (1000 observations, clustered standard errors)
#>   Direct effect: 0.1 per standard deviation of the instrument
#>   Pattern: North, effective weight 1.943
#>   First-stage F: 669.2
#> 
#>  term estimate std.error conf.low conf.high
#>     x   0.5061   0.03886   0.2584    0.7373
#> 
#>   Anderson-Rubin p-value for no effect: 6.33e-11
```

[`spliv_sensitivity_path()`](https://koren6684.github.io/spliv/reference/spliv_sensitivity_path.md)
accepts the same method, and
[`spliv_tipping_point()`](https://koren6684.github.io/spliv/reference/spliv_tipping_point.md)
then gives the direct effect at which the test no longer rejects.

## Spillovers

The instrument may also affect the outcome in other places. A spillover
averages the instrument over the districts within a given distance in
the same year. Its effective weight is Moran’s I of the instrument.

``` r

nearby <- spliv_spillover(~ lat, ~ lon, cutoff = 200, time = ~ year)
spliv(y ~ x | z, d, fe = ~ district + year, vcov = "cluster", cluster = ~ district,
      delta = 0.1, violation_pattern = nearby)
#> 2SLS with UCI intervals (1000 observations, clustered standard errors)
#>   Direct effect: 0.1 per standard deviation of the instrument
#>   Pattern: Spillover, effective weight 0.5626
#>   First-stage F: 669.2
#> 
#>  term estimate std.error conf.low conf.high
#>     x   0.5061   0.03886   0.3818    0.6259
```

If places affect each other in another way, such as through trade or
migration routes, `weights` accepts a matrix with the exposure of each
place to every other.

## Spatial correlation and randomization inference

[`spliv_conley()`](https://koren6684.github.io/spliv/reference/spliv_conley.md)
allows for errors that are correlated between nearby districts and over
time.

``` r

spatial <- spliv_conley(~ lat, ~ lon, cutoff = 300, unit = ~ district, time = ~ year, lag = 2)
spliv(y ~ x | z, d, fe = ~ district + year, vcov = spatial, delta = 0.1)
#> 2SLS with UCI intervals (1000 observations, Conley standard errors)
#>   Direct effect: 0.1 per standard deviation of the instrument
#>   First-stage F: 875.3
#> 
#>  term estimate std.error conf.low conf.high
#>     x   0.5061   0.03586   0.3519    0.6552
```

[`spliv_ri()`](https://koren6684.github.io/spliv/reference/spliv_ri.md)
reassigns the rainfall of entire years, which keeps the spatial pattern
of each year.

``` r

spliv_ri(y ~ x | z, d, unit = ~ district, time = ~ year, fe = ~ district,
         draws = 199, seed = 1)
#> Randomization inference, shuffling years (199 draws)
#>   2SLS estimate for x: 0.4945
#>   p-value for an effect of 0: 0.005
#>   95% set: [0.4205, 0.5619]
```

## Estimating the direct effect

If the instrument moves the treatment less in some part of the sample,
the direct effect can be estimated rather than assumed. In the data
below, rainfall has a direct effect of 0.1 and hardly affects income in
irrigated districts. A BPE design (van Kippersluis and Rietveld 2018)
requires that the direct effect be the same inside and outside this
subset.

``` r

d$irrigated <- d$district %% 4 == 0
d$x <- d$z * ifelse(d$irrigated, 0.2, 1) + shock + rnorm(1000)
d$y <- 0.5 * d$x + 0.1 * d$z + shock + rnorm(1000)
irrigated <- bpe_design("Irrigated districts", ~ irrigated,
                        rationale = "Rainfall affects conflict directly in the same way in all districts.")
spliv(y ~ x | z, d, fe = ~ district + year, vcov = "cluster", cluster = ~ district,
      method = "bpe", bpe_design = irrigated)
#> 2SLS with BPE intervals (1000 observations, clustered standard errors)
#>   Subset: Irrigated districts; first stage 0.1192 inside and 1.041 outside
#>   First-stage F: 140.1
#> 
#>  term estimate std.error conf.low conf.high
#>     x   0.5852   0.07309   0.4419    0.7284
```

## References

Anderson, T. W., and Rubin, H. (1949). Estimation of the parameters of a
single equation in a complete system of stochastic equations. *Annals of
Mathematical Statistics*, 20(1), 46–63.

Conley, T. G., Hansen, C. B., and Rossi, P. E. (2012). Plausibly
exogenous. *Review of Economics and Statistics*, 94(1), 260–272.

van Kippersluis, H., and Rietveld, C. A. (2018). Beyond plausibly
exogenous. *The Econometrics Journal*, 21(3), 316–331.
