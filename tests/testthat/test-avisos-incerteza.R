curva_cd <- function() validar_curva(dados_eurachem_a52(corrigido = TRUE), concentracao_mg_L, absorbancia, replica)
curva_s <- function() validar_curva(dados_enxofre_magalhaes2024(), fracao_massica_mg_kg, contagens, replica)

test_that("Significant lack of fit triggers a warning but the result is still returned", {
  o <- ajustar_curva(curva_cd(), "ols")
  expect_warning(z <- retrocalcular_concentracao(o, 0.133), "significant lack of fit")
  expect_true(is.finite(z$u_padrao))
  avisos <- character()
  withCallingHandlers(incerteza_monte_carlo(o, 0.133, n = 2e4, semente = 1),
    warning = function(w) { avisos <<- c(avisos, conditionMessage(w)); invokeRestart("muffleWarning") })
  expect_true(any(grepl("significant lack of fit", avisos)))
})

test_that("Extrapolation triggers a warning and is flagged in the output", {
  o <- ajustar_curva(curva_s(), "ols")
  expect_warning(z <- retrocalcular_concentracao(o, c(1860.67, 9000)), "outside the calibrated range")
  expect_identical(z$dentro_faixa, c(TRUE, FALSE))
  m <- suppressWarnings(incerteza_monte_carlo(o, 9000, n = 2e4, semente = 1))
  expect_false(m$dentro_faixa)
})

test_that("An adequate fit used inside its range raises no warning", {
  o <- ajustar_curva(curva_s(), "ols")
  expect_no_warning(z <- retrocalcular_concentracao(o, c(1860.67, 4174.33)))
  expect_true(all(z$dentro_faixa))
  w <- ajustar_curva(curva_s(), "wls", covariancia = "pesos_absolutos")
  expect_no_warning(retrocalcular_concentracao(w, c(1860.67, 4174.33), modelo_sinal = "dp_linear"))
})

test_that("The cadmium WLS parabola also shows weighted lack of fit (not reported in the article)", {
  q <- ajustar_curva(curva_cd(), "wls", grau = 2, covariancia = "pesos_absolutos")
  expect_equal(q$diagnosticos$falta_ajuste$estatistica, 5.35, tolerance = 1e-3)
  expect_equal(q$diagnosticos$ajuste_pesos$razao, 1.724, tolerance = 1e-3)
  expect_warning(retrocalcular_concentracao(q, 0.133), "lack of fit")
})
