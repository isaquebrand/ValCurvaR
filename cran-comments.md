## Submission

This is an update of ValCurvaR from 0.1.0 to 0.1.1.

* It fixes a bug in the uncertainty of back-calculated concentrations for
  weighted (WLS) fits. Version 0.1.0 used the dimensionless residual scale of
  `lm()` as the signal standard deviation, so these uncertainties were wrong
  by orders of magnitude. Results for weighted fits therefore change; this is
  stated in NEWS.md.
* It adds quadratic calibration, Monte Carlo propagation of uncertainty
  (JCGM 101:2008), warnings for significant lack of fit and extrapolation, and
  a second example dataset.
* Messages, documentation, the vignette and the PDF report template are now
  in English. No exported function, argument or column was renamed or
  removed.
* References in DESCRIPTION are given as plain citations.

## Test environments

* Local: Windows 11, R 4.6.2, `R CMD check --as-cran`.
* GitHub Actions: ubuntu-latest, windows-latest and macos-latest (R release).
* win-builder: R-devel.

## R CMD check results

0 errors | 0 warnings | 0 notes (local Windows check).

## Reverse dependencies

There are no reverse dependencies.
