## Update submission (0.8.2 -> 0.9.2)

Main changes since 0.8.2:

* `rpsurv()` fits interval-censored data.
* New function `rpcr()`: a flexible parametric Fine-Gray model for competing
  risks, with a robust variance.
* Non-linear covariate effects accept fixed knots, and `predict()` returns
  standardised survival and survival differences, and the restricted mean
  survival time.
* Predictions now warn when the fitted survival increases with time.
* Exported functions have new names without underscores. The old names still
  work and give a deprecation warning.

See NEWS.md for details.

## Test environments

* Local: Ubuntu 24.04, R 4.5.1

## R CMD check results

0 errors | 0 warnings | 1 note

* Compilation used the non-portable flag '-mno-omit-leaf-frame-pointer'. It
  comes from the configuration of the local Ubuntu build of R, not from the
  package.

## Reverse dependencies

One on CRAN, survalis (same maintainer). Its tests that use rpsurv pass with
rpsurv 0.9.2.
