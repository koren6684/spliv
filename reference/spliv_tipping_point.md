# The direct effect that overturns a result

The direct effect that overturns a result

## Usage

``` r
spliv_tipping_point(path)
```

## Arguments

- path:

  The result of
  [`spliv_sensitivity_path()`](https://koren6684.github.io/spliv/reference/spliv_sensitivity_path.md).

## Value

For each treatment, the smallest `delta` at which the interval includes
zero. It is solved for exactly and does not depend on the grid of the
path. The value is 0 if the interval already includes zero, and `Inf` if
the direct effect does not move the estimate.
