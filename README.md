# ValCurvaR

> **Warning:** version 0.1.0 (CRAN) miscalculates the uncertainty of
> back-calculated concentrations in weighted (WLS) fits. OLS results and all
> concentrations are correct. Until 0.1.1 reaches CRAN, install the fixed
> version: `remotes::install_github("isaquebrand/ValCurvaR")`

Transparent tools for linearity studies and the validation of analytical
calibration curves in R. The package keeps the replicates, assesses lack of
fit and heteroscedasticity, compares OLS and WLS fits, propagates the
uncertainty of back-calculated concentrations (GUM and Monte Carlo) and
draws calibration, residual, variance and prediction-uncertainty plots.

## Minimal example

```r
dados <- validar_curva(dados_brutos, concentracao, sinal, replica)
ajuste <- ajustar_curva(dados, metodo = "auto")
diagnosticos <- diagnosticar_curva(ajuste)
painel_calibracao(ajuste)
```

For a wide table, supply only the concentration column. Every other numeric
column is treated as a replicate and converted automatically:

```r
curva <- validar_curva(dados_horizontais, concentracao)
```

The automatic choice is a recommendation based on diagnostics; the decision
to approve the range and the model remains with the laboratory.

## Additional diagnostics

`diagnosticar_curva()` collects Shapiro-Wilk, Anderson-Darling,
Kolmogorov-Smirnov with the Lilliefors correction and Ryan-Joiner for the
residuals; Brown-Forsythe, Breusch-Pagan, Goldfeld-Quandt and Cochran for the
variance; Durbin-Watson and Breusch-Godfrey for independence; and
standardized and studentized residuals, leverage, Cook's distance, DFFITS,
DFBETAS and Grubbs for influence.

```r
diagnosticos$normalidade
diagnosticos$cochran
diagnosticos$grubbs
diagnosticos$independencia
grafico_qq(ajuste, semente = 2026)
grafico_influencia(ajuste)
analisar_sensibilidade(ajuste)
```

`analisar_sensibilidade()` refits the model leaving one observation out only
to measure its impact on the estimates. It never changes the data nor
recommends the automatic exclusion of a measurement. The package does not
transform the data to force normality.

## Uncertainty of back-calculated concentrations

```r
retrocalcular_concentracao(ajuste, sinal = 0.133, k = 2)
incerteza_monte_carlo(ajuste, sinal = 0.133, k = 2, semente = 1)
```

Both functions warn, without blocking the calculation, when the curve shows
significant lack of fit or when a concentration falls outside the calibrated
range.

## Detection and quantification limits

```r
calcular_limites(ajuste)                          # 3.3 s/b and 10 s/b
calcular_limites(ajuste_ols, "din32645")          # constant variance only
calcular_limites(ajuste, "iso11843")              # critical and minimum detectable value
calcular_limites(ajuste, "branco", branco = sinais_do_branco)
```

Calculated limits are estimates: confirm them with samples near that level.

## Full PDF report

Once the curve is fitted, a complete technical report is generated through
R Markdown with a single command:

```r
gerar_relatorio_pdf(ajuste, "relatorio-calibracao.pdf")
```

## Example data

```r
dados <- dados_eurachem_a52()
curva <- validar_curva(dados, concentracao_mg_L, absorbancia, replica)
ajuste_ols <- ajustar_curva(curva, metodo = "ols")
ajuste_wls <- ajustar_curva(curva, metodo = "wls")
comparar_modelos(ajuste_ols, ajuste_wls)
painel_calibracao(ajuste_wls)
```

`dados_enxofre_magalhaes2024()` provides the sulfur calibration data of
de Magalhaes et al. (2024), used by the package tests to reproduce that
article's results.
