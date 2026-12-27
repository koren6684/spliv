# Where and when the instrument may affect the outcome directly

Describes a violation of the exclusion restriction that is stronger in
some places or periods than in others. Pass the result to the
`violation_pattern` argument of
[`spliv()`](https://koren6684.github.io/spliv/reference/spliv.md),
[`spliv_sensitivity_path()`](https://koren6684.github.io/spliv/reference/spliv_sensitivity_path.md)
or
[`spliv_ri()`](https://koren6684.github.io/spliv/reference/spliv_ri.md).

## Usage

``` r
spliv_pattern(
  name,
  pattern,
  rationale = NULL,
  normalize = c("mean_abs", "max_abs", "sd", "effective", "none"),
  center = FALSE
)
```

## Arguments

- name:

  A short name.

- pattern:

  The relative size of the direct effect in each row of the data: a
  one-sided formula such as `~ distance` or `~ region == "Sahel"`, a
  function of the data, or a vector with one value per row.

- rationale:

  Optional. Why the direct effect should follow this pattern.

- normalize:

  How the pattern is scaled. With `"mean_abs"`, the default, `delta` is
  the average size of the direct effect in the sample, so patterns can
  be compared with each other and with a uniform direct effect. With
  `"max_abs"`, `delta` is the size where the pattern peaks; with `"sd"`,
  the pattern has a standard deviation of one; with `"effective"`, the
  pattern moves the estimate exactly as much as a uniform direct effect
  of size `delta`; and `"none"` uses the pattern as it is.

- center:

  Subtract the mean of the pattern first?

## Value

An object of class `spliv_pattern`.

## See also

[`spliv_spillover()`](https://koren6684.github.io/spliv/reference/spliv_spillover.md)
for direct effects that come from nearby places.

## Examples

``` r
remote <- spliv_pattern("Remote areas", ~ travel_time)
early  <- spliv_pattern("Before 2000", ~ year < 2000)
```
