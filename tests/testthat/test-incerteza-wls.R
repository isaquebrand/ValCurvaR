test_that("WLS signal uncertainty is on the signal scale, not the unit-weight scale", {
  d <- validar_curva(dados_eurachem_a52(corrigido = TRUE), concentracao_mg_L, absorbancia, replica)
  w <- ajustar_curva(d, "wls", pesos = "variancia_nivel")
  z <- retro(w, 0.133, k = 4)
  # Level variance linearly interpolated at the back-calculated concentration.
  v <- tapply(d$.y, d$.x, var)
  v_x0 <- approx(as.numeric(names(v)), v, xout = z$concentracao)$y
  sigma <- summary(w$modelo)$sigma
  expect_equal(z$u_sinal, sigma * sqrt(v_x0) / 2, tolerance = 1e-8)
  expect_lt(z$u_padrao, 0.02)
  wa <- ajustar_curva(d, "wls", pesos = "variancia_nivel", covariancia = "pesos_absolutos")
  expect_equal(retro(wa, 0.133, k = 4)$u_sinal, sqrt(v_x0) / 2, tolerance = 1e-6)
})

test_that("Absolute covariance requires inverse-variance weights", {
  d <- validar_curva(curva_homocedastica, concentracao, sinal, replica)
  expect_error(ajustar_curva(d, "wls", pesos = "1/x", covariancia = "pesos_absolutos"), "inverse-variance weights")
})

test_that("Prediction band and uncertainty graph agree with back-calculation", {
  d <- validar_curva(dados_eurachem_a52(corrigido = TRUE), concentracao_mg_L, absorbancia, replica)
  for (fit in list(ajustar_curva(d, "ols"), ajustar_curva(d, "wls", pesos = "modelo_dp"),
                   ajustar_curva(d, "ols", grau = 2))) {
    grDevices::pdf(NULL)
    g <- grafico_incerteza_predicao(fit, k = 3)
    grDevices::dev.off()
    i <- c(20, 120, 180)
    z <- retro(fit, ValCurvaR:::.prever(fit, g$concentracao[i]), k = 3)
    expect_equal(z$u_padrao, g$u[i], tolerance = 1e-8)
  }
})

test_that("Quadratic back-calculation inverts the fitted curve", {
  d <- validar_curva(dados_eurachem_a52(corrigido = TRUE), concentracao_mg_L, absorbancia, replica)
  q <- ajustar_curva(d, "ols", grau = 2)
  x <- c(0.15, 0.5, 0.85)
  expect_equal(retro(q, ValCurvaR:::.prever(q, x))$concentracao, x, tolerance = 1e-10)
})

test_that("Zero concentration does not produce infinite relative errors", {
  d <- validar_curva(enxofre_magalhaes, concentracao, contagens, replica)
  o <- ajustar_curva(d, "ols")
  a <- avaliar_adequacao(o, list(erro_relativo_retrocalculo_max_percentual = 50))
  expect_true(all(is.finite(a$criterios$valor)))
  expect_true(is.na(a$retrocalculo_por_nivel$vies_percentual[1]))
  expect_true(all(is.finite(comparar_modelos(o, ajustar_curva(d, "wls"))$erro_relativo_medio_percentual)))
})

test_that("Graph functions can be combined in a multi-panel layout", {
  d <- validar_curva(curva_homocedastica, concentracao, sinal, replica)
  o <- ajustar_curva(d, "ols")
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  graphics::par(mfrow = c(2, 2))
  grafico_incerteza_predicao(o, k = 1)
  expect_identical(graphics::par("mfrow"), c(2L, 2L))
})
