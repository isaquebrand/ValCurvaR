din <- data.frame(c = seq(.05, .5, by = .05),
                  s = c(3060, 3522, 3707, 4280, 5058, 5510, 5703, 6205, 7156, 7178))
ajuste_din <- function(...) ajustar_curva(validar_curva(din, c, s), "ols", ...)
lim <- function(...) suppressWarnings(calcular_limites(...))
enxofre <- function(...) ajustar_curva(validar_curva(enxofre_magalhaes, concentracao, contagens, replica), ...)

test_that("DIN 32645 example: decision, detection and quantification limits", {
  # Reference values quoted in the documentation of chemCal 0.2.3: 0.07 and
  # 0.14 from the standard, 0.0698 from Dintest and 0.2121 from Procontrol
  # 3.1. The documentation notes that the last digits of 0.2121 are not
  # reproduced; chemCal itself gives 0.21196, and so does this package.
  z <- lim(ajuste_din(), "din32645")
  expect_equal(round(z$valor_critico, 4), 0.0698)
  expect_equal(round(z$ld, 2), 0.14)
  expect_equal(z$lq, 0.21196, tolerance = 1e-4)
  expect_equal(z$lq, 0.2121, tolerance = 1e-3)
})

test_that("DIN quantification limit satisfies its definition", {
  a <- ajuste_din(); z <- lim(a, "din32645", k = 3, k_lq = 2)
  u <- ValCurvaR:::.propagar(a, z$lq, z$s_sinal / sqrt(3))$u
  expect_equal(qt(.995, 8) * u / z$lq, 1 / 2, tolerance = 1e-7)
})

test_that("Curve and blank criteria follow the multiplier formula", {
  a <- enxofre("ols"); b <- unname(coef(a$modelo)[2])
  z <- lim(a)
  expect_equal(c(z$ld, z$lq), c(3.3, 10) * summary(a$modelo)$sigma / b)
  expect_true(is.na(z$valor_critico))
  s0 <- sd(a$dados$.y[a$dados$.x == 0])
  expect_equal(lim(a, "branco", fatores = c(3, 10))$ld, 3 * s0 / b)
  expect_equal(lim(a, "branco", branco = c(1, 2, 3), k = 4)$lq, 10 / 2 / b)
})

test_that("ISO 11843 OLS reproduces the closed-form critical value and noncentral t", {
  a <- enxofre("ols"); x <- a$dados$.x; n <- length(x); z <- lim(a, "iso11843", k = 2)
  u0 <- summary(a$modelo)$sigma / coef(a$modelo)[[2]] *
    sqrt(1 / 2 + 1 / n + mean(x)^2 / sum((x - mean(x))^2))
  expect_equal(z$valor_critico, qt(.95, n - 2) * u0)
  expect_equal(pt(qt(.95, n - 2), n - 2, ncp = z$ld / u0), .05, tolerance = 1e-6)
  expect_true(is.na(z$lq))
})

test_that("ISO 11843 WLS solves its own equation and uses the variance near zero", {
  w <- enxofre("wls", pesos = "modelo_dp"); z <- lim(w, "iso11843")
  u <- sqrt(ValCurvaR:::.variancia_sinal(w, z$ld) + w$covariancia_coeficientes[1, 1]) / z$inclinacao
  expect_equal(z$ld, z$valor_critico + qt(.95, 34) * u, tolerance = 1e-7)
  expect_lt(z$ld, lim(enxofre("ols"), "iso11843")$ld)
})

test_that("Limits are invariant to the sign and scale of the signal", {
  neg <- transform(din, s = 1e4 - 2 * s)
  a <- ajustar_curva(validar_curva(neg, c, s), "ols")
  for (cr in c("curva", "din32645", "iso11843"))
    expect_equal(lim(a, cr)[c("valor_critico", "ld", "lq")], lim(ajuste_din(), cr)[c("valor_critico", "ld", "lq")], tolerance = 1e-6)
})

test_that("Invalid requests are refused", {
  expect_error(calcular_limites(lm(s ~ c, din)), "valcurva_fit")
  expect_error(calcular_limites(ajuste_din(grau = 2)), "straight-line")
  expect_error(calcular_limites(enxofre("wls"), "din32645"), "constant variance")
  expect_error(calcular_limites(ajuste_din(), "branco"), "at least two blank")
  expect_error(calcular_limites(ajuste_din(), "branco", branco = c(5, 5, 5)), "do not vary")
  expect_error(calcular_limites(ajuste_din(), branco = 1:3), "only with")
  expect_error(calcular_limites(ajuste_din(), "iso11843", alfa = .7), "between 0 and 0.5")
  expect_error(calcular_limites(ajuste_din(), k = 0), "at least one")
})

test_that("Warnings flag unreliable or extrapolated limits", {
  cd <- validar_curva(dados_eurachem_a52(), concentracao_mg_L, absorbancia, replica)
  msg <- testthat::capture_warnings(calcular_limites(ajustar_curva(cd, "ols")))
  expect_match(msg, "lack of fit", all = FALSE)
  expect_match(msg, "unequal variances", all = FALSE)
  expect_match(msg, "below the lowest non-zero standard", all = FALSE)
  expect_match(msg, "ten times the LOD", all = FALSE)
  expect_warning(calcular_limites(enxofre("ols"), "branco", branco = c(1, 2, 3)), "only 3 signals")
})

test_that("WLS limits warn about variances from few replicates", {
  msg <- testthat::capture_warnings(calcular_limites(enxofre("wls", pesos = "modelo_dp"), "iso11843"))
  expect_match(msg, "few replicates", all = FALSE)
})
