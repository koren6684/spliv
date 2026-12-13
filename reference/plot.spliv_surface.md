# Contour Plot of a Sensitivity Surface

Draws the interval endpoint closest to zero over the two sensitivity
parameters, with the frontier where the interval first includes zero.
Uses ggplot2 when it is installed and base graphics otherwise.

## Usage

``` r
# S3 method for class 'spliv_surface'
plot(x, fill = c("bound", "excludes_zero"), main = NULL, ...)
```

## Arguments

- x:

  A `spliv_surface` from
  [`spliv_sensitivity_surface()`](https://koren6684.github.io/spliv/reference/spliv_sensitivity_surface.md).

- fill:

  `"bound"` (the interval endpoint closest to zero) or
  `"excludes_zero"`.

- main:

  Plot title.

- ...:

  Unused.

## Value

A ggplot object when ggplot2 is installed; otherwise `x`, invisibly.
