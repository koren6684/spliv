## Submission

This is an update from spliv 0.2.1 to 0.3.2. It rebuilds the Beyond
Plausibly Exogenous estimator as a joint IV model with an Anderson-Rubin
interval, adds Conley spatial and serial standard errors, randomization
inference and two-dimensional sensitivity surfaces, and fixes the defects
found in an independent audit of the code. NEWS.md lists the changes,
including changes in defaults and in the units of some arguments.

## Test environments

* GitHub Actions: ubuntu-latest (R release and R devel), macos-latest
  (R release), windows-latest (R release)
* Local: Ubuntu, R release, `R CMD check --as-cran`

## R CMD check results

0 errors | 0 warnings | 0 notes

## Reverse dependencies

There are no reverse dependencies on CRAN.
