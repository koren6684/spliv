# Estimate the direct effect from a subset with a different first stage

Describes a Beyond Plausibly Exogenous (BPE) design. The researcher
names, in advance, a subset in which the instrument moves the treatment
less than it does elsewhere. The direct effect of the instrument is then
estimated jointly with the effect of the treatment, assuming that the
direct effect is the same inside and outside the subset.

## Usage

``` r
bpe_design(name, subset, rationale)
```

## Arguments

- name:

  A short name.

- subset:

  The subset: a one-sided formula such as `~ cropland == 0`, a function
  of the data, or a logical vector with one value per row.

- rationale:

  Why the direct effect should be the same inside and outside the
  subset.

## Value

An object of class `spliv_bpe_design`.

## Details

The model is `y = beta x + gamma z + controls + u`, with the instrument
outside the subset as the excluded instrument. It does not need a first
stage of zero in the subset, only one that differs from the first stage
elsewhere. Controls and fixed effects are estimated separately in the
two groups.

Use the design with `spliv(method = "bpe")`. With `method = "uci"` or
`"ltz"`, `delta` is how much larger the direct effect may be outside the
subset than inside it.

## References

van Kippersluis, H., and Rietveld, C. A. (2018). Beyond plausibly
exogenous. *The Econometrics Journal*, 21(3), 316–331.

## Examples

``` r
bpe_design("No cropland", ~ cropland == 0,
           rationale = "Drought affects pastoral conflict similarly in both areas.")
#> $name
#> [1] "No cropland"
#> 
#> $subset
#> ~cropland == 0
#> <environment: 0x55f0b49faf78>
#> 
#> $rationale
#> [1] "Drought affects pastoral conflict similarly in both areas."
#> 
#> attr(,"class")
#> [1] "spliv_bpe_design"
```
