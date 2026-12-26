#' Compare OLS and WLS calibration models
#'
#' Every column is computed on the same, unweighted scale for both fits, so
#' the rows can be compared: `r2` is `1 - SQres/SQtot` with unweighted sums,
#' and `rmse_sinal` is the unweighted root mean squared residual. The relative
#' back-calculation error ignores levels at zero concentration, where it is
#' undefined.
#'
#' @param ols An OLS `valcurva_fit` object.
#' @param wls A WLS `valcurva_fit` object.
#' @return A data frame intended as decision support, not an automatic approval.
#' @export
comparar_modelos <- function(ols, wls) {
  if (!inherits(ols, "valcurva_fit") || !inherits(wls, "valcurva_fit"))
    .valcurva_abort("Supply two objects produced by `ajustar_curva()`.")
  make_row <- function(x) {
    y <- x$dados$.y; res <- y - stats::fitted(x$modelo)
    back <- .inverter(x, y); nz <- x$dados$.x != 0
    co <- unname(stats::coef(x$modelo))
    data.frame(metodo = toupper(x$metodo), grau = .grau(x), pesos = x$estrategia_pesos,
               intercepto = co[1], inclinacao = co[2],
               r2 = 1 - sum(res^2) / sum((y - mean(y))^2),
               rmse_sinal = sqrt(mean(res^2)),
               vies_medio_retrocalculado = mean(back - x$dados$.x),
               erro_relativo_medio_percentual = if (any(nz)) mean(abs((back[nz] - x$dados$.x[nz]) / x$dados$.x[nz])) * 100 else NA_real_)
  }
  rbind(make_row(ols), make_row(wls))
}

#' Back-calculate concentration with GUM uncertainty propagation
#'
#' The measurement model is the inverse of the fitted calibration function
#' (`x = (y - a) / b` for a straight line; the root on the monotonic branch for
#' a parabola). The full covariance matrix of the fitted coefficients is kept
#' in the combined uncertainty: `u2(x) = [u2(y) + g'Vg] / f'(x)^2`, with
#' `g = (1, x, x^2)`.
#'
#' @param ajuste A `valcurva_fit` object.
#' @param sinal Numeric vector of instrumental responses.
#' @param k Number of replicate signals averaged for each result.
#' @param u_sinal Standard uncertainty of each reported (mean) signal. If
#'   `NULL`, it is derived from the fit: `sqrt(var(y | x) / k)`, where
#'   `var(y | x)` is the residual variance for OLS and `escala / w(x)` for WLS,
#'   with `w(x)` the weight at the predicted concentration (`escala` is the
#'   weighted residual variance, or 1 with `covariancia = "pesos_absolutos"`).
#' @param nivel Confidence level.
#' @param fator_cobertura Optional coverage factor. If `NULL`, a two-sided
#'   Student t factor using the regression degrees of freedom is used.
#' @param modelo_sinal How `var(y | x)` is obtained when `u_sinal` is `NULL`:
#'   `"pesos"` (from the fit, as above) or `"dp_linear"` (square of a straight
#'   line fitted to the level standard deviations against concentration).
#' @details Two warnings are issued, without blocking the calculation, because
#'   the propagated uncertainty assumes an adequate model used inside its
#'   range: when the lack-of-fit test of the fit is significant at 5% (the
#'   residual variance then mixes model error with repeatability, and the
#'   uncertainty is not reliable), and when a back-calculated concentration
#'   falls outside the calibrated range (extrapolation).
#' @return A data frame with concentration, combined and expanded GUM
#'   uncertainty, and the individual variance contributions (in squared
#'   concentration units). `contribuicao_cov_intercepto_inclinacao` holds the
#'   sum of all covariance terms. `dentro_faixa` tells whether the
#'   concentration lies within the calibrated range.
#' @export
retrocalcular_concentracao <- function(ajuste, sinal, k = 1L, u_sinal = NULL,
                                       nivel = .95, fator_cobertura = NULL,
                                       modelo_sinal = c("pesos", "dp_linear")) {
  if (!inherits(ajuste, "valcurva_fit")) .valcurva_abort("`ajuste` must be a `valcurva_fit` object.")
  if (!is.numeric(sinal) || any(!is.finite(sinal)) || length(k) != 1L || k < 1L)
    .valcurva_abort("`sinal` must be finite and `k` must be at least one.")
  modelo_sinal <- match.arg(modelo_sinal)
  xhat <- unname(.inverter(ajuste, sinal))
  if (anyNA(xhat)) .valcurva_abort("At least one signal has no solution on the monotonic branch of the quadratic curve.")
  if (is.null(u_sinal)) u_sinal <- sqrt(.variancia_sinal(ajuste, xhat, modelo_sinal) / k)
  if (!is.numeric(u_sinal) || any(!is.finite(u_sinal)) || any(u_sinal < 0))
    .valcurva_abort("`u_sinal` must contain finite, non-negative standard uncertainties.")
  u_sinal <- rep(u_sinal, length.out = length(sinal))
  p <- .propagar(ajuste, xhat, u_sinal)
  gl_regressao <- stats::df.residual(ajuste$modelo)
  fator <- if (is.null(fator_cobertura)) stats::qt((1 + nivel) / 2, gl_regressao) else fator_cobertura
  if (!is.numeric(fator) || length(fator) != 1L || !is.finite(fator) || fator <= 0)
    .valcurva_abort("`fator_cobertura` must be a positive number.")
  out <- data.frame(
    sinal = sinal, concentracao = xhat, u_sinal = u_sinal,
    u_padrao = p$u, fator_cobertura = fator, U_expandida = fator * p$u,
    nivel = nivel, gl_regressao = gl_regressao,
    contribuicao_sinal = p$var_sinal, contribuicao_intercepto = p$diag_terms[, 1],
    contribuicao_inclinacao = p$diag_terms[, 2]
  )
  if (.grau(ajuste) == 2L) out$contribuicao_quadratico <- p$diag_terms[, 3]
  out$contribuicao_cov_intercepto_inclinacao <- p$covariancias
  out$dentro_faixa <- .dentro_faixa(ajuste, xhat)
  .avisos_incerteza(ajuste, out)
  out
}

.dentro_faixa <- function(ajuste, x) {
  rng <- range(ajuste$dados$.x); tol <- 1e-9 * max(1, abs(rng))
  x >= rng[1] - tol & x <= rng[2] + tol
}

.avisos_incerteza <- function(ajuste, tabela) {
  lof <- ajuste$diagnosticos$falta_ajuste
  if (isTRUE(lof$disponivel) && is.finite(lof$p_valor) && lof$p_valor < .05)
    .valcurva_warn(sprintf(paste0(
      "The curve shows significant lack of fit (F = %.3g; p = %.3g): the residual variance includes model error ",
      "and the calculated uncertainty is not reliable. Review the model (degree, range) before using the result."),
      lof$estatistica, lof$p_valor))
  fora <- !tabela$dentro_faixa
  if (any(fora)) {
    rng <- range(ajuste$dados$.x)
    .valcurva_warn(sprintf(paste0(
      "Concentration outside the calibrated range [%s; %s] (extrapolation) for signal(s) %s: ",
      "the model and its uncertainty have not been verified in this region."),
      format(rng[1]), format(rng[2]), paste(format(tabela$sinal[fora]), collapse = ", ")))
  }
  invisible(NULL)
}
