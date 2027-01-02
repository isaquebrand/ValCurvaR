curva_cd <- function() validar_curva(dados_eurachem_a52(corrigido = TRUE), concentracao_mg_L, absorbancia, replica)
curva_s <- function() validar_curva(dados_enxofre_magalhaes2024(), fracao_massica_mg_kg, contagens, replica)

test_that("Monte Carlo is reproducible and restores the random-number state", {
  o <- ajustar_curva(curva_cd(), "ols")
  set.seed(42); antes <- .Random.seed
  a <- suppressWarnings(incerteza_monte_carlo(o, 0.133, n = 2e4, semente = 7))
  expect_identical(.Random.seed, antes)
  b <- suppressWarnings(incerteza_monte_carlo(o, 0.133, n = 2e4, semente = 7))
  expect_identical(a$u_mc, b$u_mc)
})

test_that("Exact inversion of each trial matches the deterministic inverse", {
  for (g in 1:2) {
    f <- ajustar_curva(curva_cd(), "ols", grau = g)
    B <- matrix(coef(f$modelo), 3, g + 1, byrow = TRUE)
    y <- c(0.03, 0.133, 0.21)
    expect_equal(ValCurvaR:::.inverter_amostras(f, B, y), ValCurvaR:::.inverter(f, y), tolerance = 1e-12)
  }
})

test_that("With absolute weights the Monte Carlo reproduces the article's WLS uncertainties", {
  w <- ajustar_curva(curva_s(), "wls", pesos = "variancia_nivel", covariancia = "pesos_absolutos")
  m <- suppressWarnings(incerteza_monte_carlo(w, c(1860.67, 4174.33), modelo_sinal = "dp_linear", n = 2e5, semente = 1))
  expect_equal(m$u_mc, c(0.39, 0.58), tolerance = 1e-2)
  expect_equal(m$fator_gum, rep(qt(.975, df.residual(w$modelo)), 2))
  expect_equal(m$u_mc, m$u_gum, tolerance = 5e-3)
})

test_that("With covariance estimated from residuals the trials follow a t distribution", {
  o <- ajustar_curva(curva_s(), "ols")
  m <- suppressWarnings(incerteza_monte_carlo(o, 4174.33, n = 2e5, semente = 1))
  gl <- df.residual(o$modelo)
  expect_equal(m$u_mc / m$u_gum, sqrt(gl / (gl - 2)), tolerance = 1e-2)
  expect_equal(m$fator_gum, qt(.975, gl))
})

test_that("Uncertainty of the standards adds to the Monte Carlo uncertainty", {
  o <- ajustar_curva(curva_cd(), "ols")
  m0 <- suppressWarnings(incerteza_monte_carlo(o, 0.133, n = 2e4, semente = 3))
  mz <- suppressWarnings(incerteza_monte_carlo(o, 0.133, n = 2e4, semente = 3, u_padroes = 0))
  expect_identical(m0$u_mc, mz$u_mc)
  m1 <- suppressWarnings(incerteza_monte_carlo(o, 0.133, n = 2e4, semente = 3, u_padroes = 0.03))
  expect_gt(m1$u_mc, 1.1 * m0$u_mc)
  expect_true(attr(m1, "inclui_padroes"))
  expect_error(suppressWarnings(incerteza_monte_carlo(o, 0.133, n = 2e4, u_padroes = c(0.01, 0.02))), "one per level")
})

test_that("Validation is left undecided when the numerical precision is insufficient", {
  o <- ajustar_curva(curva_s(), "ols")
  expect_warning(m <- incerteza_monte_carlo(o, 4174.33, n = 5000, semente = 1), "increase `n`")
  expect_true(is.na(m$gum_validado))
  expect_false(m$precisao_suficiente)
})

test_that("Monte Carlo graph runs", {
  o <- ajustar_curva(curva_cd(), "ols", grau = 2)
  m <- suppressWarnings(incerteza_monte_carlo(o, c(0.03, 0.2), n = 2e4, semente = 1))
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  expect_invisible(grafico_monte_carlo(m, 2))
  expect_invisible(grafico_monte_carlo(m, 1, main = "titulo", xlab = "Cd"))
  expect_error(grafico_monte_carlo(m, 3), "indice")
})

test_that("GUM and Monte Carlo use the same coverage factor, also with absolute weights", {
  for (cv in c("escalada", "pesos_absolutos")) {
    w <- ajustar_curva(curva_s(), "wls", pesos = "variancia_nivel", covariancia = cv)
    z <- suppressWarnings(retrocalcular_concentracao(w, 4174.33))
    m <- suppressWarnings(incerteza_monte_carlo(w, 4174.33, n = 2e5, semente = 1))
    expect_equal(m$U_gum, z$U_expandida)
    expect_equal((m$limite_superior_mc - m$limite_inferior_mc) / 2, z$U_expandida, tolerance = 2e-2)
  }
})
