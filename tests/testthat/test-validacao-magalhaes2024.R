# Validation against de Magalhaes et al. (2024), Braz. J. Anal. Chem. 11(43).
# Tolerances follow the number of digits printed in the article. Where the
# article and the data disagree, the test documents what the data give.

curva_enxofre <- function() validar_curva(enxofre_magalhaes, concentracao, contagens, replica)
curva_cadmio <- function() validar_curva(dados_eurachem_a52(corrigido = TRUE), concentracao_mg_L, absorbancia, replica)
u_coef <- function(fit) unname(sqrt(diag(fit$covariancia_coeficientes)))

test_that("Table II, sulfur OLS: coefficients, uncertainties and covariance", {
  o <- ajustar_curva(curva_enxofre(), "ols")
  expect_equal(unname(coef(o$modelo)), c(171.33, 161.39), tolerance = 5e-5)
  expect_equal(u_coef(o), c(21.65, 0.89), tolerance = 6e-3)
  expect_equal(o$covariancia_coeficientes[1, 2], -14.0393, tolerance = 1e-5)
  expect_equal(mean(o$dados$.x), 17.6917, tolerance = 1e-5)   # OLS centroid
  expect_equal(mean(o$dados$.y), 3026.58, tolerance = 1e-5)
})

test_that("Table II, sulfur OLS: predicted concentrations and uncertainty (K = 1)", {
  o <- ajustar_curva(curva_enxofre(), "ols")
  z <- retro(o, c(1860.67, 4174.33, 9000), k = 1)
  expect_equal(z$concentracao, c(10.48, 24.80, 54.70), tolerance = 1e-3)
  expect_equal(z$u_padrao[1:2], c(0.56, 0.56), tolerance = 1e-2)
  # The article prints 1.21 for the sample signal; that is the expanded
  # uncertainty (t(34) x u = 2.032 x 0.596), not the standard one.
  expect_equal(z$U_expandida[3], 1.21, tolerance = 1e-2)
})

test_that("Table II, sulfur WLS: inverse-variance weights taken as known", {
  w <- ajustar_curva(curva_enxofre(), "wls", pesos = "variancia_nivel", covariancia = "pesos_absolutos")
  expect_equal(unname(coef(w$modelo)), c(179.26, 161.46), tolerance = 5e-5)
  expect_equal(u_coef(w), c(4.70, 0.79), tolerance = 5e-3)
  # Printed as -9440 in the article; the data give -0.944 (a factor of 1e4).
  expect_equal(w$covariancia_coeficientes[1, 2], -0.944, tolerance = 1e-3)
  expect_lt(abs(w$diagnosticos$ajuste_pesos$razao - 1), 0.1)
})

test_that("Table II, sulfur WLS: prediction uncertainty with linear SD model", {
  w <- ajustar_curva(curva_enxofre(), "wls", pesos = "variancia_nivel", covariancia = "pesos_absolutos")
  z <- retro(w, c(1860.67, 4174.33, 9000), k = 1, modelo_sinal = "dp_linear")
  expect_equal(z$concentracao, c(10.43, 24.74, 54.63), tolerance = 1e-3)
  expect_equal(z$u_padrao[1:2], c(0.39, 0.58), tolerance = 1e-2)
  # As for OLS, the printed 2.03 for the sample is the expanded uncertainty.
  expect_equal(z$U_expandida[3], 2.03, tolerance = 1e-2)
})

test_that("Sulfur WLS: the 'most precise region' 1.5239 is the weighted centroid", {
  w <- ajustar_curva(curva_enxofre(), "wls", pesos = "variancia_nivel", covariancia = "pesos_absolutos")
  V <- w$covariancia_coeficientes
  expect_equal(-V[1, 2] / V[2, 2], 1.5239, tolerance = 1e-4)
})

test_that("Sulfur: Cochran does not reach significance at 5% with the Table I data", {
  # The article states that Cochran indicates heteroscedasticity; with all 36
  # values (the article keeps the two Grubbs outliers) it does not.
  d <- ajustar_curva(curva_enxofre(), "ols")$diagnosticos$cochran
  expect_equal(d$estatistica, 0.420, tolerance = 1e-3)
  expect_equal(d$valor_critico_5_percentual, 0.4447, tolerance = 1e-3)
  expect_identical(ajustar_curva(curva_enxofre(), "auto")$metodo, "ols")
})

test_that("Table III, cadmium: level standard deviations", {
  s <- ajustar_curva(curva_cadmio(), "ols")$diagnosticos$resumo_niveis$dp_sinal
  expect_equal(s, c(0.000577, 0.001528, 0.002000, 0.001528, 0.002646), tolerance = 1e-3)
})

test_that("Table IV and Fig. 3, cadmium straight-line OLS and its lack of fit", {
  o <- ajustar_curva(curva_cadmio(), "ols")
  expect_equal(unname(coef(o$modelo)), c(0.0097, 0.23766667), tolerance = 1e-6)
  expect_equal(u_coef(o), c(0.002847, 0.004956), tolerance = 1e-3)
  expect_equal(o$covariancia_coeficientes[1, 2], -1.228205e-05, tolerance = 1e-6)
  expect_equal(summary(o$modelo)$sigma, 0.005429, tolerance = 1e-3)
  expect_equal(summary(o$modelo)$r.squared, 0.9944, tolerance = 1e-4)
  lof <- o$diagnosticos$falta_ajuste
  expect_equal(lof$ss_falta_ajuste / lof$gl_falta_ajuste, 0.000117067, tolerance = 1e-5)
  expect_equal(lof$ss_erro_puro / lof$gl_erro_puro, 3.2e-06, tolerance = 1e-6)
  expect_equal(lof$estatistica, 36.583, tolerance = 1e-4)
  expect_equal(qf(.95, lof$gl_falta_ajuste, lof$gl_erro_puro), 3.708, tolerance = 1e-3)
})

u_em <- function(fit, x, ...) retro(fit, ValCurvaR:::.prever(fit, x), ...)$u_padrao
pol_2f <- function(x) -0.0033 * x^4 - 0.0018 * x^3 + 0.0101 * x^2 + 0.0033 * x + 0.003

test_that("Fig. 2(E), cadmium straight-line OLS: u(c) against concentration (Eq. 1)", {
  o <- ajustar_curva(curva_cadmio(), "ols")
  x <- c(0, 0.25, 0.5, 0.75, 1)
  # Polynomial printed in the figure for K = 1: 0.0088x2 - 0.0088x + 0.0258.
  expect_equal(u_em(o, x, k = 1), 0.0088 * x^2 - 0.0088 * x + 0.0258, tolerance = 2e-3)
  expect_equal(u_em(o, c(0, 0.5, 1), k = 16), c(0.0133, 0.0082, 0.0133), tolerance = 1e-2)
  expect_equal(which.min(u_em(o, seq(0, 1, by = 0.05))), 11L)  # minimum at the centroid, 0.5 mg/L
})

test_that("Fig. 2(F), cadmium straight-line WLS: barycenter and u(c) against concentration", {
  w <- ajustar_curva(curva_cadmio(), "wls", pesos = "variancia_nivel", covariancia = "pesos_absolutos")
  V <- w$covariancia_coeficientes
  expect_equal(-V[1, 2] / V[2, 2], 0.23, tolerance = 1e-2)
  # Signal SD from a straight line fitted to the five level SDs (0.220 version).
  md <- coef(lm(dp_sinal ~ concentracao, ValCurvaR:::.level_summary(w$dados)))
  expect_equal(unname(md), c(0.000621, 0.002068), tolerance = 1e-3)
  x <- c(0, 0.25, 0.5, 0.75, 1)
  # The printed curve is a quartic approximation (R2 = 0.9963), so points agree within 7%.
  expect_equal(u_em(w, x, modelo_sinal = "dp_linear"), pol_2f(x), tolerance = 7e-2)
})

test_that("Table V and Fig. 4, cadmium quadratic OLS", {
  q <- ajustar_curva(curva_cadmio(), "ols", grau = 2)
  expect_equal(unname(coef(q$modelo)), c(-0.00204, 0.30671, -0.06905), tolerance = 1e-3)
  expect_equal(summary(q$modelo)$sigma, 0.002288, tolerance = 1e-3)
  expect_equal(summary(q$modelo)$r.squared, 0.9991, tolerance = 1e-4)
  lof <- q$diagnosticos$falta_ajuste
  expect_equal(lof$ss_falta_ajuste / lof$gl_falta_ajuste, 1.54095e-05, tolerance = 1e-5)
  expect_equal(lof$estatistica, 4.815, tolerance = 1e-3)
  expect_equal(qf(.95, lof$gl_falta_ajuste, lof$gl_erro_puro), 4.103, tolerance = 1e-3)
  # The article gives u(c) from 0.019 to 0.031 mg/L for K = 1; those values
  # are the expanded uncertainty (t(12) = 2.179 times u).
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  u <- grafico_incerteza_predicao(q, k = 1)$u
  expect_equal(range(u) * qt(.975, 12), c(0.019, 0.031), tolerance = 3e-2)
})

test_that("Table VI, cadmium quadratic WLS: coefficients, uncertainties and covariance matrix", {
  q <- ajustar_curva(curva_cadmio(), "wls", pesos = "variancia_nivel", grau = 2, covariancia = "pesos_absolutos")
  expect_equal(unname(coef(q$modelo)), c(-0.000918166, 0.30110662, -0.06224945), tolerance = 1e-6)
  expect_equal(u_coef(q), c(0.000689964, 0.00567432, 0.00665795), tolerance = 1e-5)
  ref <- matrix(c( 4.760506e-07, -3.472725e-06,  3.767259e-06,
                  -3.472725e-06,  3.219796e-05, -3.691866e-05,
                   3.767259e-06, -3.691866e-05,  4.43283e-05), 3, byrow = TRUE)
  expect_equal(unname(q$covariancia_coeficientes), ref, tolerance = 1e-5)
})

test_that("Eurachem A5 data: 0.230 versus the corrected 0.220", {
  orig <- validar_curva(dados_eurachem_a52(), concentracao_mg_L, absorbancia, replica)
  expect_equal(sd(orig$.y[orig$.x == 0.9]), 0.008386, tolerance = 1e-3)
  # With 0.230 the Cochran test flags heteroscedasticity, so "auto" picks WLS.
  expect_identical(ajustar_curva(orig, "auto")$metodo, "wls")
  expect_identical(ajustar_curva(curva_cadmio(), "auto")$metodo, "ols")
})
