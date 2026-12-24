# Validate a Confirmatory BPE Design

Runs the joint BPE diagnostics for a pre-specified design without
fitting the final model: the first stage inside and outside the subset,
the first-stage F statistic for their difference, an Anderson-Rubin
interval for the treatment effect, the subset's first stage as a share
of the full-sample first stage, the full-sample IV estimate, and the
eligibility checks. See
[`spliv()`](https://koren6684.github.io/spliv/reference/spliv.md) for
the joint BPE model.

## Usage

``` r
bpe_validate_design(
  formula,
  data,
  design,
  fe = NULL,
  fe_engine = c("fixest", "lfe"),
  vcov = c("iid", "hc1", "cluster"),
  cluster = NULL,
  bpe_nuisance = c("by_subset", "shared"),
  bpe_min_n_S = 200,
  bpe_min_clusters_S = 30,
  bpe_min_varZ_S = 1e-06,
  bpe_equiv_ratio = 0.2,
  level = 0.95,
  scale_instrument = c("residual_sd", "none")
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

- design:

  A
  [`bpe_design()`](https://koren6684.github.io/spliv/reference/bpe_design.md)
  object.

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

- bpe_nuisance:

  `"by_subset"` (default) estimates fixed effects, controls, and the
  intercept separately inside and outside the subset, as subset
  regressions do; `"shared"` uses one set for the whole sample.

- bpe_min_n_S:

  Minimum number of observations required both in the subset and outside
  it. Default `200`. This is a floor for estimating the subset-specific
  terms; weak identification is handled by the Anderson-Rubin interval
  rather than by a sample-size or F threshold.

- bpe_min_clusters_S:

  Minimum number of clusters required both in the subset and outside it
  when `vcov = "cluster"`. Default `30`.

- bpe_min_varZ_S:

  Minimum residual variance of the instrument required in each group.
  Default `1e-6`.

- bpe_equiv_ratio:

  Reporting threshold for the subset's first stage as a share of the
  full-sample first stage. Reported in the diagnostics; it does not
  determine eligibility, because the joint model does not require a zero
  first stage in the subset. Default `0.2`.

- level:

  Confidence level for the reported intervals.

- scale_instrument:

  One of `"residual_sd"` (default) or `"none"`.

## Value

An object of class `"spliv_bpe_validation"`.

## Examples

``` r
set.seed(2)
d <- data.frame(z = rnorm(400), inactive = rep(c(TRUE, FALSE), each = 200))
d$x <- ifelse(d$inactive, 0, 1) * d$z + rnorm(400)
d$y <- 0.5 * d$x + 0.2 * d$z + rnorm(400)
design <- bpe_design("Inactive", ~ inactive,
  rationale = "The treatment channel is absent.",
  transportability_rationale = "The direct-effect mechanism applies to the target sample.")
bpe_validate_design(y ~ x | z, d, design, vcov = "hc1", bpe_min_n_S = 100)
#> BPE design: Inactive (nuisance: by_subset) 
#>   observations in subset / outside: 200 / 200 
#>   first stage in subset: 0.0517 [-0.08029, 0.1837] ; outside: 0.863 ; full sample: 0.429 
#>   subset first stage as a share of the full-sample first stage: [-0.1686, 0.4096] 
#>   first-stage F for the subset difference: 64.07 
#>   Anderson-Rubin interval: [0.2972, 0.7613] 
#>   BPE eligibility checks passed. 
```
