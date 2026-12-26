# Internal helpers shared by back-calculation, prediction bands and the
# inverse-prediction uncertainty graph. Every path uses the same measurement
# model and the same signal-variance model, so tables and graphs agree.

.grau <- function(ajuste) if (is.null(ajuste$grau)) 1L else as.integer(ajuste$grau)

.matriz_x <- function(x, grau) outer(x, 0:grau, `^`)

.covariancia <- function(ajuste) {
  if (!is.null(ajuste$covariancia_coeficientes)) ajuste$covariancia_coeficientes else stats::vcov(ajuste$modelo)
}

.prever <- function(ajuste, x) drop(.matriz_x(x, .grau(ajuste)) %*% stats::coef(ajuste$modelo))

.derivada <- function(ajuste, x) {
  co <- unname(stats::coef(ajuste$modelo))
  if (.grau(ajuste) == 1L) rep(co[2], length(x)) else co[2] + 2 * co[3] * x
}

# Concentration from signal. For the quadratic model the root on the
# monotonic branch that covers the calibrated range is returned.
.inverter <- function(ajuste, y) {
  co <- unname(stats::coef(ajuste$modelo))
  if (.grau(ajuste) == 1L) {
    if (co[2] == 0) .valcurva_abort("The slope of the curve cannot be zero.")
    return((y - co[1]) / co[2])
  }
  a <- co[3]; b <- co[2]
  rng <- range(ajuste$dados$.x)
  sentido <- sign(.prever(ajuste, rng[2]) - .prever(ajuste, rng[1]))
  vapply(y, function(yi) {
    if (abs(a) < .Machine$double.eps) return((yi - co[1]) / b)
    disc <- b^2 - 4 * a * (co[1] - yi)
    if (disc < 0) return(NA_real_)
    raizes <- (-b + c(-1, 1) * sqrt(disc)) / (2 * a)
    ok <- sign(b + 2 * a * raizes) == sentido
    if (!any(ok)) return(NA_real_)
    raizes <- raizes[ok]
    raizes[which.min(abs(raizes - mean(rng)))]
  }, numeric(1))
}

.modelo_dp <- function(dados) {
  s <- .level_summary(dados)
  if (sum(is.finite(s$dp_sinal)) < 2L)
    .valcurva_abort("The standard-deviation model requires replicates at two or more levels.")
  stats::lm(dp_sinal ~ concentracao, data = s)
}

.dp_modelado <- function(modelo_dp, x) {
  s <- unname(stats::predict(modelo_dp, newdata = data.frame(concentracao = x)))
  if (any(!is.finite(s)) || any(s <= 0))
    .valcurva_abort("The linear standard-deviation model predicts a non-positive value; it cannot be used at this concentration.")
  s
}

# Variance of one instrumental reading at concentration x.
# OLS: residual variance. WLS: scale / w(x), where w(x) follows the weighting
# strategy and scale is 1 for absolute inverse-variance weights.
.variancia_sinal <- function(ajuste, x, modelo_sinal = c("pesos", "dp_linear")) {
  modelo_sinal <- match.arg(modelo_sinal)
  if (modelo_sinal == "dp_linear") {
    md <- if (!is.null(ajuste$modelo_dp)) ajuste$modelo_dp else .modelo_dp(ajuste$dados)
    return(.dp_modelado(md, x)^2)
  }
  sigma2 <- summary(ajuste$modelo)$sigma^2
  if (ajuste$metodo == "ols") return(rep(sigma2, length(x)))
  escala <- if (identical(ajuste$covariancia, "pesos_absolutos")) 1 else sigma2
  w <- switch(ajuste$estrategia_pesos,
    variancia_nivel = {
      s <- .level_summary(ajuste$dados)
      1 / stats::approx(s$concentracao, s$dp_sinal^2, xout = x, rule = 2)$y
    },
    modelo_dp = 1 / .dp_modelado(ajuste$modelo_dp, x)^2,
    "1/x" = 1 / abs(x), "1/x2" = 1 / x^2,
    "1/y" = 1 / abs(.prever(ajuste, x)), "1/y2" = 1 / .prever(ajuste, x)^2)
  if (any(!is.finite(w)) || any(w <= 0))
    .valcurva_abort("The weight is undefined at this concentration (for example, 1/x weights at x = 0).")
  escala / w
}

# GUM propagation for x = f^-1(y; beta), written in matrix form so it covers
# the straight line and the parabola: u2(x) = [u2(y) + g' V g] / f'(x)^2,
# with g = (1, x, x^2, ...). The full coefficient covariance matrix is kept.
.propagar <- function(ajuste, x, u_sinal) {
  g <- .matriz_x(x, .grau(ajuste)); V <- .covariancia(ajuste); d <- .derivada(ajuste, x)
  if (any(d == 0)) .valcurva_abort("The derivative of the curve is zero at this point; the concentration is not identifiable.")
  diag_terms <- sweep(g^2, 2, diag(V), `*`) / d^2
  total_coef <- rowSums((g %*% V) * g) / d^2
  list(u = sqrt(pmax(u_sinal^2 / d^2 + total_coef, 0)),
       var_sinal = u_sinal^2 / d^2, diag_terms = diag_terms,
       covariancias = total_coef - rowSums(diag_terms), derivada = d)
}
