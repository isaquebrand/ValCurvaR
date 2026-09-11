## CRAN resubmission comments

* This is a new submission, resubmitted after CRAN review.
* Added method references to `DESCRIPTION` in the requested auto-link format.
* `gerar_relatorio_pdf()` now writes to `tempdir()` by default. A user-supplied
  `arquivo` path remains supported.
* Acronyms: OLS means ordinary least squares; WLS means weighted least squares;
  CV means coefficient of variation; DP means standard deviation; DFFITS and
  DFBETA are standard regression-influence diagnostics.
* Local R CMD check --as-cran: 0 errors, 0 warnings; one Windows-only note
  reporting that the current system time could not be verified.
* GitHub Actions R CMD check passed on macOS, Windows, and Linux:
  https://github.com/isaquebrand/ValCurvaR/actions/runs/31185329237
