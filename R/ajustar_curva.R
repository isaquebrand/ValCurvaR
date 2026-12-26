#' Fit an analytical calibration curve
#'
#' @param dados Validated data from [validar_curva()] or a data frame with
#'   internal `.x` and `.y` columns.
#' @param metodo One of `"auto"`, `"ols"` or `"wls"`. With `"auto"`, WLS is
#'   chosen when the Brown-Forsythe test (p < 0.05) or the Cochran test
#'   (statistic above its 5% critical value) indicates unequal variances; the
#'   result of both tests is stored in `selecao`.
#' @param pesos WLS strategy. `"variancia_nivel"` uses the inverse experimental
#'   variance at each concentration; `"modelo_dp"` uses the inverse square of a
#'   straight line fitted to the level standard deviations against
#'   concentration, which smooths variances estimated from few replicates;
#'   the other choices are empirical relative weights.
#' @param grau Polynomial degree of the calibration function: `1` (straight
#'   line) or `2` (parabola).
#' @param covariancia How the coefficient covariance matrix is obtained for
#'   WLS. `"escalada"` multiplies it by the weighted residual variance, as
#'   [stats::lm()] does. `"pesos_absolutos"` treats inverse-variance weights as
#'   known (scale fixed at 1); it is only allowed with `"variancia_nivel"` or
#'   `"modelo_dp"`. Ignored for OLS.
#' @return A `valcurva_fit` object.
#' @export
ajustar_curva <- function(dados, metodo = c("auto", "ols", "wls"),
                          pesos = c("variancia_nivel", "modelo_dp", "1/x", "1/x2", "1/y", "1/y2"),
                          grau = 1L, covariancia = c("escalada", "pesos_absolutos")) {
  metodo <- match.arg(metodo); pesos <- match.arg(pesos); covariancia <- match.arg(covariancia)
  if (!all(c(".x", ".y") %in% names(dados))) .valcurva_abort("Use `validar_curva()` before fitting the curve.")
  if (!(length(grau) == 1L && grau %in% c(1, 2))) .valcurva_abort("`grau` must be 1 (straight line) or 2 (parabola).")
  grau <- as.integer(grau)
  if (length(unique(dados$.x)) < grau + 2L) .valcurva_abort("Not enough concentration levels for the chosen degree.")
  bf <- .brown_forsythe(dados$.y, dados$.x)
  cochran <- .cochran_test(dados$.y, dados$.x)
  het_bf <- isTRUE(bf$disponivel) && is.finite(bf$p_valor) && bf$p_valor < .05
  het_cochran <- isTRUE(cochran$disponivel) && cochran$estatistica > cochran$valor_critico_5_percentual
  selected <- if (metodo == "auto") (if (het_bf || het_cochran) "wls" else "ols") else metodo
  if (selected == "wls" && covariancia == "pesos_absolutos" && !pesos %in% c("variancia_nivel", "modelo_dp"))
    .valcurva_abort("`covariancia = \"pesos_absolutos\"` requires inverse-variance weights (`variancia_nivel` or `modelo_dp`).")
  modelo_dp <- if (selected == "wls" && pesos == "modelo_dp") .modelo_dp(dados) else NULL
  weights <- if (selected == "wls") .make_weights(dados, pesos, modelo_dp) else rep(1, nrow(dados))
  model <- .ajustar_lm(dados, weights, grau, selected == "wls")
  V <- stats::vcov(model)
  if (selected == "wls" && covariancia == "pesos_absolutos") V <- V / summary(model)$sigma^2
  output <- structure(list(modelo = model, dados = dados, metodo = selected, grau = grau,
                           estrategia_pesos = if (selected == "wls") pesos else "nenhuma",
                           pesos = weights, modelo_dp = modelo_dp,
                           covariancia = if (selected == "wls") covariancia else "escalada",
                           covariancia_coeficientes = V,
                           selecao_automatica = metodo == "auto",
                           selecao = list(brown_forsythe_p = bf$p_valor,
                                          cochran_estatistica = cochran$estatistica,
                                          cochran_critico_5_percentual = cochran$valor_critico_5_percentual,
                                          heterocedasticidade_brown_forsythe = het_bf,
                                          heterocedasticidade_cochran = het_cochran)),
                      class = "valcurva_fit")
  output$diagnosticos <- diagnosticar_curva(output)
  output
}

.ajustar_lm <- function(dados, weights, grau = 1L, ponderado = TRUE) {
  formula <- if (grau == 1L) .y ~ .x else .y ~ .x + I(.x^2)
  if (ponderado) stats::lm(formula, data = dados, weights = weights) else stats::lm(formula, data = dados)
}

.make_weights <- function(data, strategy, modelo_dp = NULL) {
  x <- data$.x; y <- data$.y
  if (strategy == "variancia_nivel") {
    vars <- tapply(y, x, stats::var)
    if (anyNA(vars) || any(vars <= 0)) .valcurva_abort("Variance weights require at least two replicates and a positive variance at every level.")
    return(1 / unname(vars[as.character(x)]))
  }
  if (strategy == "modelo_dp") {
    if (is.null(modelo_dp)) modelo_dp <- .modelo_dp(data)
    return(1 / .dp_modelado(modelo_dp, x)^2)
  }
  base <- switch(strategy, "1/x" = abs(x), "1/x2" = x^2, "1/y" = abs(y), "1/y2" = y^2)
  if (any(base <= 0)) .valcurva_abort("The chosen weighting scheme does not accept a zero concentration or signal.")
  1 / base
}

.equacao <- function(ajuste, digitos = 8) {
  co <- unname(stats::coef(ajuste$modelo)); f <- function(v) formatC(v, digits = digitos, format = "g")
  if (.grau(ajuste) == 1L) sprintf("signal = %s + %s * concentration", f(co[1]), f(co[2])) else
    sprintf("signal = %s + %s * concentration + %s * concentration^2", f(co[1]), f(co[2]), f(co[3]))
}

#' @export
print.valcurva_fit <- function(x, ...) {
  cat("ValCurvaR", toupper(x$metodo), if (.grau(x) == 2L) "quadratic" else "linear", "fit\n")
  cat(.equacao(x), "\n")
  if (x$metodo == "wls") cat("weights:", x$estrategia_pesos, "| covariance:", x$covariancia, "\n")
  cat("n =", nrow(x$dados), "| levels =", length(unique(x$dados$.x)), "\n")
  invisible(x)
}
