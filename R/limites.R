#' Detection and quantification limits from a calibration curve
#'
#' Estimates the limit of detection (LOD) and the limit of quantification (LOQ)
#' in concentration units. Limits obtained by calculation are estimates and
#' should be confirmed with samples near the estimated level.
#'
#' @param ajuste A straight-line `valcurva_fit` object.
#' @param criterio One of:
#'   * `"curva"`: `fatores * s / b`, where `s` is the standard deviation of the
#'     signal (residual standard deviation for OLS; standard deviation at zero
#'     concentration under the weighting model for WLS) and `b` the slope.
#'   * `"branco"`: the same expression with `s` taken from blank signals.
#'   * `"din32645"`: decision limit, detection limit and quantification limit
#'     by the calibration method of DIN 32645. OLS only.
#'   * `"iso11843"`: critical value and minimum detectable value following the
#'     linear calibration approach of ISO 11843-2. For OLS the noncentral t
#'     distribution is used; for WLS the minimum detectable value is solved
#'     iteratively with Student's t, which is an approximation. This approach
#'     does not define a quantification limit, so `lq` is `NA`.
#' @param k Number of readings averaged for each sample.
#' @param branco Numeric vector of blank signals, used only by `"branco"`. When
#'   omitted, the replicates at zero concentration in the curve are used.
#' @param fatores Multipliers for LOD and LOQ in `"curva"` and `"branco"`. Use
#'   `c(3, 10)` for the 3s convention.
#' @param alfa,beta Probabilities of false positive and false negative for
#'   `"din32645"` and `"iso11843"`. Default: 0.01 for `"din32645"` and 0.05 for
#'   `"iso11843"`.
#' @param k_lq Inverse of the relative half-width of the confidence interval
#'   accepted at the DIN 32645 quantification limit (3 means about 33%).
#' @return A data frame with `criterio`, `valor_critico`, `ld`, `lq`,
#'   `s_sinal`, `inclinacao` and `k`. Values that the criterion does not define
#'   are `NA`. Warnings point to lack of fit, unequal variances in an OLS fit,
#'   limits below the lowest non-zero standard, and a calibration range more
#'   than ten times the LOD, which tends to inflate the limits.
#' @details For WLS, `"iso11843"` depends on the signal variance near zero, which
#'   is poorly known with few replicates, so the real error rates can exceed
#'   `alfa` and `beta`. A warning is given below ten replicates per level.
#' @examples
#' curva <- validar_curva(dados_eurachem_a52(), concentracao_mg_L, absorbancia, replica)
#' ajuste <- ajustar_curva(curva, metodo = "ols")
#' suppressWarnings(calcular_limites(ajuste))
#' suppressWarnings(calcular_limites(ajuste, "din32645"))
#' suppressWarnings(calcular_limites(ajuste, "iso11843"))
#' @export
calcular_limites <- function(ajuste, criterio = c("curva", "branco", "din32645", "iso11843"),
                             k = 1L, branco = NULL, fatores = c(3.3, 10),
                             alfa = NULL, beta = alfa, k_lq = 3) {
  if (!inherits(ajuste, "valcurva_fit")) .valcurva_abort("`ajuste` must be a `valcurva_fit` object.")
  criterio <- match.arg(criterio)
  if (.grau(ajuste) != 1L) .valcurva_abort("Detection limits are implemented only for straight-line curves (`grau = 1`).")
  numero <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x)
  if (!numero(k) || k < 1) .valcurva_abort("`k` must be at least one.")
  if (!is.numeric(fatores) || length(fatores) != 2L || any(!is.finite(fatores)) || any(fatores <= 0))
    .valcurva_abort("`fatores` must contain two positive numbers.")
  if (!numero(k_lq) || k_lq <= 0) .valcurva_abort("`k_lq` must be a positive number.")
  if (!is.null(branco) && criterio != "branco") .valcurva_abort("`branco` is used only with `criterio = \"branco\"`.")
  if (is.null(alfa)) alfa <- if (criterio == "din32645") .01 else .05
  if (is.null(beta)) beta <- alfa
  if (!numero(alfa) || !numero(beta) || min(alfa, beta) <= 0 || max(alfa, beta) >= .5)
    .valcurva_abort("`alfa` and `beta` must be between 0 and 0.5.")
  if (criterio == "din32645" && ajuste$metodo != "ols")
    .valcurva_abort("DIN 32645 assumes constant variance; refit with `metodo = \"ols\"` in a narrow range or use `\"iso11843\"`.")

  b <- abs(unname(stats::coef(ajuste$modelo))[2])
  if (b == 0) .valcurva_abort("The slope of the curve cannot be zero.")
  gl <- stats::df.residual(ajuste$modelo); V <- .covariancia(ajuste)
  critico <- lq <- NA_real_
  s <- if (criterio == "branco") .dp_branco(ajuste, branco) else sqrt(.variancia_sinal(ajuste, 0))
  if (criterio %in% c("curva", "branco")) {
    ld <- fatores[1] * s / sqrt(k) / b
    lq <- fatores[2] * s / sqrt(k) / b
  } else {
    u0 <- sqrt(s^2 / k + V[1, 1]) / b
    critico <- stats::qt(1 - alfa, gl) * u0
    if (criterio == "din32645") {
      ld <- critico + stats::qt(1 - beta, gl) * u0
      meia_largura <- function(x) stats::qt(1 - alfa / 2, gl) * .propagar(ajuste, x, s / sqrt(k))$u
      lq <- .resolver_limite(function(x) x - k_lq * meia_largura(x), ld)
    } else if (ajuste$metodo == "ols") {
      tc <- stats::qt(1 - alfa, gl)
      ld <- u0 * stats::uniroot(function(d) suppressWarnings(stats::pt(tc, gl, ncp = d)) - beta,
                                c(0, 37), tol = 1e-10)$root
    } else {
      ld <- .resolver_limite(function(x) x - critico - stats::qt(1 - beta, gl) *
        sqrt(.variancia_sinal(ajuste, x) / k + V[1, 1]) / b, critico)
    }
  }
  out <- data.frame(criterio = criterio, valor_critico = critico, ld = ld, lq = lq,
                    s_sinal = s, inclinacao = unname(stats::coef(ajuste$modelo))[2], k = k)
  .avisos_limites(ajuste, out)
  out
}

.dp_branco <- function(ajuste, branco) {
  if (is.null(branco)) branco <- ajuste$dados$.y[ajuste$dados$.x == 0]
  if (!is.numeric(branco) || any(!is.finite(branco)) || length(branco) < 2L)
    .valcurva_abort("Supply at least two blank signals in `branco` or include replicates at zero concentration in the curve.")
  s <- stats::sd(branco)
  if (s == 0) .valcurva_abort("The blank signals do not vary; the limit cannot be estimated from them.")
  if (length(branco) < 10L)
    .valcurva_warn(sprintf("The blank standard deviation comes from only %d signals; ten or more are usually recommended.", length(branco)))
  s
}

# First root of f above `inicio`; f is negative there and grows with x.
.resolver_limite <- function(f, inicio) {
  sup <- 2 * inicio; i <- 0L
  while (f(sup) < 0 && i < 30L) { sup <- 2 * sup; i <- i + 1L }
  if (f(sup) < 0) .valcurva_abort("No finite limit exists: the uncertainty grows as fast as the concentration.")
  inf <- if (f(inicio) < 0) inicio else 0
  stats::uniroot(f, c(inf, sup), tol = 1e-10 * sup)$root
}

.avisos_limites <- function(ajuste, tabela) {
  x <- ajuste$dados$.x; menor <- min(x[x > 0]); d <- ajuste$diagnosticos
  lof <- d$falta_ajuste
  if (isTRUE(lof$disponivel) && is.finite(lof$p_valor) && lof$p_valor < .05)
    .valcurva_warn(sprintf("The curve shows significant lack of fit (p = %.3g); the limits are not reliable until the model or range is reviewed.", lof$p_valor))
  if (tabela$criterio != "branco" && ajuste$metodo == "ols" &&
      (isTRUE(ajuste$selecao$heterocedasticidade_brown_forsythe) || isTRUE(ajuste$selecao$heterocedasticidade_cochran)))
    .valcurva_warn("There is evidence of unequal variances; OLS limits may be biased. Consider WLS or a narrower range.")
  if (tabela$criterio == "iso11843" && ajuste$metodo == "wls" && min(d$resumo_niveis$n) < 10L)
    .valcurva_warn("WLS limits rely on variances estimated from few replicates; the real false positive and false negative rates may exceed the nominal ones.")
  limites <- c(LOD = tabela$ld, LOQ = tabela$lq); abaixo <- is.finite(limites) & limites < menor
  if (any(abaixo))
    .valcurva_warn(sprintf("%s below the lowest non-zero standard (%s): extrapolated, confirm with samples at that level.",
                           paste(names(limites)[abaixo], collapse = " and "), format(menor)))
  if (tabela$criterio != "branco" && max(x) > 10 * tabela$ld)
    .valcurva_warn("The highest standard is more than ten times the LOD; high levels can inflate the limits. Consider a low-range curve.")
  invisible(NULL)
}
