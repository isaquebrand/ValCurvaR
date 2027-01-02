# ValCurvaR 0.2.0

## New features

* `calcular_limites()`: limits of detection and quantification by four
  criteria: calibration curve (`3.3 s/b` and `10 s/b`), blank signals,
  DIN 32645, and the linear calibration approach of ISO 11843-2. It warns
  about lack of fit, unequal variances, extrapolated limits and calibration
  ranges too wide for a detection limit.

# ValCurvaR 0.1.1

## Bug fixes

* `retrocalcular_concentracao()`: for WLS fits the standard uncertainty of the
  signal is now computed on the signal scale, `sqrt(escala / w(x0) / k)`, with
  the weight interpolated or modelled at the back-calculated concentration.
  Version 0.1.0 used `summary(lm)$sigma`, which is dimensionless with `1/s^2`
  weights, so the concentration uncertainty was wrong by orders of magnitude.
* `grafico_calibracao()` and `grafico_incerteza_predicao()` use the same
  propagation as the back-calculation. For WLS, the prediction limits and the
  uncertainty curve now follow the variance model across the range.
* The plotting functions no longer restore the whole `par()`, so they can be
  combined with `par(mfrow = ...)`.
* Automatic selection (`metodo = "auto"`) also considers the Cochran test.
* Back-calculation relative errors no longer return `Inf` at a zero
  concentration level (`avaliar_adequacao()`, `comparar_modelos()`).
* `validar_curva()` refuses negative standard concentrations, in long and wide
  tables. Zero and negative signals are still accepted.
* `comparar_modelos()` computes R2 and RMSE on the same unweighted scale for
  OLS and WLS.
* For WLS, normality and Grubbs use weighted residuals, and lack of fit uses
  weighted sums of squares.
* All messages, warnings, plot labels, documentation and the PDF report are
  now in English. Function, argument and column names are unchanged.

## New features

* `ajustar_curva(grau = 2)`: quadratic calibration, with back-calculation on
  the monotonic branch and matrix propagation `[u2(y) + g'Vg] / f'(x)^2`.
* `ajustar_curva(pesos = "modelo_dp")`: weights equal to the inverse square of
  a straight line fitted to the level standard deviations.
* `ajustar_curva(covariancia = "pesos_absolutos")`: coefficient covariance
  with the variances treated as known (not scaled by chi-square/df). The
  default remains `"escalada"`.
* `retrocalcular_concentracao(modelo_sinal = "dp_linear")`.
* `retrocalcular_concentracao()` and `incerteza_monte_carlo()` warn, without
  stopping the calculation, when the curve shows significant lack of fit at
  the 5% level and when a back-calculated concentration falls outside the
  calibrated range; the output gains the column `dentro_faixa`.
* `incerteza_monte_carlo()` and `grafico_monte_carlo()`: Monte Carlo
  uncertainty of the predicted concentration (JCGM 101:2008), with exact
  inversion of the curve in every trial, a multivariate t distribution for the
  coefficients (also with absolute weights, so that the coverage factor is the
  same as in `retrocalcular_concentracao()`), optional (and correlated)
  uncertainty of the standards' concentrations, and validation of the GUM
  result with control of the numerical precision.
* Diagnostic `ajuste_pesos`: weighted chi-square and chi-square/df ratio.
* `dados_enxofre_magalhaes2024()`: 36 X-ray fluorescence counts for sulfur in
  mineral oil (Table I of de Magalhaes et al., 2024, with data from de Farias
  et al., Quim. Nova 2015). Both datasets carry their source citation in the
  `fonte` attribute and in the documentation.
* `dados_eurachem_a52(corrigido = TRUE)` replaces 0.230 with 0.220 at the
  0.9 mg/L level, as in de Magalhaes et al. (2024).
* Validation tests reproduce the examples of de Magalhaes et al. (2024),
  Braz. J. Anal. Chem. 11(43), 21-48; the script
  `inst/validacao/magalhaes2024.R` builds the comparison report.

## Documentation

* The reference to the Eurachem validation guide now cites the 3rd edition
  (Cantwell, 2025) in DESCRIPTION and in the PDF report. DESCRIPTION
  references are plain citations without links.

# ValCurvaR 0.1.0

* First CRAN release.
