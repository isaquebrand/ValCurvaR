#' Monte Carlo uncertainty of a back-calculated concentration
#'
#' Propagates distributions instead of the first-order (linearised) GUM law,
#' following JCGM 101:2008 (GUM Supplement 1). In each trial the calibration
#' coefficients, the sample signal and, optionally, the concentrations of the
#' calibration standards are drawn, and the concentration is obtained by
#' inverting the calibration function exactly (straight line or parabola).
#'
#' Coefficients are drawn from a multivariate distribution centred on the
#' fitted values with the covariance matrix of the fit. When that matrix is
#' estimated from the residuals (OLS, or WLS with `covariancia = "escalada"`),
#' a scaled multivariate t distribution with the regression degrees of freedom
#' is used, as JCGM 101 (6.4.9) prescribes for a variance estimated from data;
#' the same scale draw is applied to the signal uncertainty when it also comes
#' from the residuals. With absolute weights, normal distributions are used.
#'
#' When `u_padroes` is given, the concentration of each standard level is also
#' drawn (all replicates of a level share the draw, since they come from the
#' same solution) and the curve is refitted with the original signals and
#' weights; the shift of the coefficients is added to the trial. This
#' contribution is not included in [retrocalcular_concentracao()], so the
#' Monte Carlo uncertainty is then expected to exceed the GUM one.
#'
#' The GUM interval (`concentracao_gum` +/- `U_gum`) is validated against the
#' Monte Carlo interval as in JCGM 101 (section 8): with the GUM standard
#' uncertainty written with `digitos` significant digits as `c x 10^l`, the
#' tolerance is `0.5 x 10^l`, and the GUM result is validated when both
#' interval endpoints differ from the Monte Carlo ones by no more than it.
#' `U_gum` uses the coverage factor consistent with the Monte Carlo model:
#' Student t with the regression degrees of freedom when the covariance is
#' estimated from the residuals, and the normal quantile with absolute
#' weights. The numerical standard uncertainty of the Monte Carlo endpoints
#' is estimated from blocks of 10^4 trials (JCGM 101, 7.9). The GUM result is
#' declared validated only when the larger endpoint difference plus twice that
#' numerical uncertainty is within the tolerance, and not validated only when
#' the difference minus twice it still exceeds the tolerance; otherwise the
#' comparison is left undecided (`gum_validado = NA`) and `n` should be
#' increased.
#'
#' @param ajuste A `valcurva_fit` object.
#' @param sinal Numeric vector of instrumental responses (means of `k` readings).
#' @param k Number of replicate readings averaged for each signal.
#' @param u_sinal Optional standard uncertainty of each mean signal; see
#'   [retrocalcular_concentracao()].
#' @param n Number of Monte Carlo trials. JCGM 101 suggests at least
#'   `10^4 / (1 - nivel)`, i.e. 2e5 for a 95% interval.
#' @param nivel Coverage probability of the intervals.
#' @param modelo_sinal Signal-variance model when `u_sinal` is `NULL`; see
#'   [retrocalcular_concentracao()].
#' @param u_padroes Optional standard uncertainty of the standards'
#'   concentrations: one value for all levels or one per level, in increasing
#'   order of concentration. Use 0 for a level without uncertainty.
#' @param correlacao_padroes Correlation coefficient between the
#'   concentrations of different levels (for example, standards diluted from
#'   one stock solution share its uncertainty). Default 0.
#' @param semente Optional random seed. The previous random-number state is
#'   restored on exit.
#' @param digitos Significant digits used for the validation tolerance.
#' @details The warnings of [retrocalcular_concentracao()] about significant
#'   lack of fit and extrapolation are also issued here.
#' @return A data frame with one row per signal: the GUM estimate and
#'   uncertainty, the Monte Carlo mean, median, standard uncertainty and
#'   probabilistically symmetric interval, the fraction of trials without a
#'   solution (only possible for a parabola) and the validation of the GUM
#'   result. The trials are kept in the attribute `amostras` (one column per
#'   signal) for [grafico_monte_carlo()]. `u_numerica_limites` is the larger
#'   numerical standard uncertainty of the two Monte Carlo endpoints and
#'   `precisao_suficiente` tells whether it allows the validation decision.
#' @references JCGM 101:2008. Evaluation of measurement data - Supplement 1 to
#'   the "Guide to the expression of uncertainty in measurement" - Propagation
#'   of distributions using a Monte Carlo method.
#' @examples
#' curva <- validar_curva(dados_eurachem_a52(corrigido = TRUE),
#'                        concentracao_mg_L, absorbancia, replica)
#' ajuste <- ajustar_curva(curva, metodo = "ols")
#' incerteza_monte_carlo(ajuste, 0.133, k = 2, n = 2e4, semente = 1)
#' @export
incerteza_monte_carlo <- function(ajuste, sinal, k = 1L, u_sinal = NULL, n = 2e5, nivel = .95,
                                  modelo_sinal = c("pesos", "dp_linear"), u_padroes = NULL,
                                  correlacao_padroes = 0, semente = NULL, digitos = 2L) {
  if (!inherits(ajuste, "valcurva_fit")) .valcurva_abort("`ajuste` must be a `valcurva_fit` object.")
  modelo_sinal <- match.arg(modelo_sinal)
  if (!(length(n) == 1L && is.finite(n) && n >= 1000)) .valcurva_abort("`n` must be a number of trials of at least 1000.")
  if (!(length(nivel) == 1L && is.finite(nivel) && nivel > 0 && nivel < 1)) .valcurva_abort("`nivel` must be between 0 and 1.")
  if (!(length(correlacao_padroes) == 1L && is.finite(correlacao_padroes) && abs(correlacao_padroes) <= 1))
    .valcurva_abort("`correlacao_padroes` must be between -1 and 1.")
  n <- as.integer(n)
  if (!is.null(semente)) {
    if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      antigo <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
      on.exit(assign(".Random.seed", antigo, envir = globalenv()), add = TRUE)
    } else {
      on.exit(if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
        rm(".Random.seed", envir = globalenv()), add = TRUE)
    }
    set.seed(semente)
  }
  gum <- retrocalcular_concentracao(ajuste, sinal, k = k, u_sinal = u_sinal, nivel = nivel,
                                    modelo_sinal = modelo_sinal)
  co <- unname(stats::coef(ajuste$modelo)); p <- length(co)
  V <- .covariancia(ajuste); gl <- stats::df.residual(ajuste$modelo)
  escalada <- ajuste$metodo == "ols" || identical(ajuste$covariancia, "escalada")
  escala <- if (escalada) gl / stats::rchisq(n, gl) else rep(1, n)
  B <- matrix(stats::rnorm(n * p), n, p) %*% .raiz_matriz(V) * sqrt(escala)
  B <- sweep(B, 2, co, `+`)
  if (!is.null(u_padroes)) {
    desloc <- .deslocamento_padroes(ajuste, u_padroes, correlacao_padroes, n)
    if (!is.null(desloc)) B <- B + desloc
  }
  sinal_do_ajuste <- is.null(u_sinal) && modelo_sinal == "pesos"
  fator_sinal <- if (sinal_do_ajuste && escalada) sqrt(escala) else rep(1, n)
  amostras <- vapply(seq_along(sinal), function(i) {
    y <- sinal[i] + gum$u_sinal[i] * stats::rnorm(n) * fator_sinal
    .inverter_amostras(ajuste, B, y)
  }, numeric(n))
  amostras <- matrix(amostras, nrow = n)
  alfa <- (1 - nivel) / 2
  fator_gum <- if (escalada) stats::qt(1 - alfa, gl) else stats::qnorm(1 - alfa)
  blocos <- n %/% 10000L
  resumo <- lapply(seq_along(sinal), function(i) {
    z <- amostras[, i]; ok <- is.finite(z)
    q <- stats::quantile(z[ok], c(alfa, .5, 1 - alfa), names = FALSE)
    l <- floor(log10(gum$u_padrao[i])) - (digitos - 1L)
    delta <- 0.5 * 10^l
    U <- fator_gum * gum$u_padrao[i]
    d_inf <- abs(gum$concentracao[i] - U - q[1])
    d_sup <- abs(gum$concentracao[i] + U - q[3])
    u_num <- if (blocos >= 2L) {
      lim <- vapply(seq_len(blocos), function(b) {
        zb <- z[((b - 1L) * 10000L + 1L):(b * 10000L)]
        stats::quantile(zb[is.finite(zb)], c(alfa, 1 - alfa), names = FALSE)
      }, numeric(2))
      max(apply(lim, 1, stats::sd)) / sqrt(blocos)
    } else NA_real_
    suficiente <- is.finite(u_num) && 2 * u_num <= delta
    data.frame(sinal = sinal[i], concentracao_gum = gum$concentracao[i], dentro_faixa = gum$dentro_faixa[i],
               u_gum = gum$u_padrao[i],
               U_gum = U, fator_gum = fator_gum, concentracao_mc = mean(z[ok]), mediana_mc = q[2],
               u_mc = stats::sd(z[ok]), limite_inferior_mc = q[1], limite_superior_mc = q[3],
               nivel = nivel, n = n, fracao_sem_solucao = mean(!ok), tolerancia = delta,
               d_inferior = d_inf, d_superior = d_sup, u_numerica_limites = u_num,
               precisao_suficiente = suficiente,
               gum_validado = if (!is.finite(u_num)) NA else if (max(d_inf, d_sup) + 2 * u_num <= delta) TRUE else
                 if (max(d_inf, d_sup) - 2 * u_num > delta) FALSE else NA)
  })
  out <- do.call(rbind, resumo)
  if (any(out$fracao_sem_solucao > 0))
    .valcurva_warn("Some trials had no solution on the monotonic branch of the parabola; the result refers to the others.")
  if (any(is.na(out$gum_validado)))
    .valcurva_warn("The numerical precision of the Monte Carlo run is not enough to validate the GUM result for every signal; increase `n`.")
  attr(out, "amostras") <- amostras
  attr(out, "inclui_padroes") <- !is.null(u_padroes)
  out
}

#' Plot the Monte Carlo distribution of a back-calculated concentration
#'
#' Histogram of the central 99.9% of the Monte Carlo trials (the tails of a t
#' distribution would otherwise compress the plot) with the coverage interval
#' (solid lines) and the GUM interval (dashed lines), plus the normal density
#' with the GUM estimate and standard uncertainty for comparison.
#'
#' @param mc Result of [incerteza_monte_carlo()].
#' @param indice Row (signal) to plot.
#' @param ... Graphical parameters passed to [graphics::hist()].
#' @return Invisibly, `mc`.
#' @export
grafico_monte_carlo <- function(mc, indice = 1L, ...) {
  z <- attr(mc, "amostras")
  if (is.null(z)) .valcurva_abort("`mc` must be the result of `incerteza_monte_carlo()`.")
  if (!(length(indice) == 1L && indice >= 1L && indice <= nrow(mc))) .valcurva_abort("Invalid `indice`.")
  pal <- .valcurva_palette(); r <- mc[indice, ]; z <- z[is.finite(z[, indice]), indice]
  lim <- stats::quantile(z, c(5e-4, 1 - 5e-4), names = FALSE)
  z <- z[z >= lim[1] & z <= lim[2]]
  args <- utils::modifyList(list(x = z, breaks = 80, freq = FALSE, col = "grey88", border = "white",
                                 xlab = "Concentration", ylab = "Density", main = "Monte Carlo"), list(...))
  do.call(graphics::hist, args)
  xs <- seq(min(z), max(z), length.out = 300)
  graphics::lines(xs, stats::dnorm(xs, r$concentracao_gum, r$u_gum), col = pal$band, lwd = 2, lty = 2)
  graphics::abline(v = c(r$limite_inferior_mc, r$limite_superior_mc), col = pal$line, lwd = 2)
  graphics::abline(v = r$concentracao_gum + c(-1, 1) * r$U_gum, col = pal$band, lwd = 2, lty = 2)
  graphics::legend("topright", bty = "n", cex = .8, lwd = 2, lty = c(1, 2),
                   col = c(pal$line, pal$band),
                   legend = c(sprintf("MC: u = %.3g", r$u_mc), sprintf("GUM: u = %.3g", r$u_gum)))
  invisible(mc)
}

.raiz_matriz <- function(S) {
  e <- eigen(S, symmetric = TRUE)
  t(e$vectors %*% (sqrt(pmax(e$values, 0)) * t(e$vectors)))
}

# Coefficient shift caused by drawing the standards' concentrations: the curve
# is refitted with the drawn concentrations, the original signals and the
# original weights.
.deslocamento_padroes <- function(ajuste, u_padroes, rho, n) {
  d <- ajuste$dados; niveis <- sort(unique(d$.x)); m <- length(niveis)
  if (!is.numeric(u_padroes) || any(!is.finite(u_padroes)) || any(u_padroes < 0) ||
      !(length(u_padroes) %in% c(1L, m)))
    .valcurva_abort(sprintf("`u_padroes` must have one value or one per level (%d), finite and non-negative.", m))
  u <- rep(u_padroes, length.out = m)
  if (all(u == 0)) return(NULL)
  C <- rho * outer(u, u); diag(C) <- u^2
  D <- matrix(stats::rnorm(n * m), n, m) %*% .raiz_matriz(C)
  idx <- match(d$.x, niveis); grau <- .grau(ajuste)
  sw <- sqrt(if (ajuste$metodo == "wls") ajuste$pesos else rep(1, nrow(d)))
  yw <- d$.y * sw
  base <- unname(stats::coef(ajuste$modelo))
  t(vapply(seq_len(n), function(i) {
    X <- .matriz_x(d$.x + D[i, idx], grau) * sw
    stats::.lm.fit(X, yw)$coefficients - base
  }, numeric(grau + 1L)))
}

# Exact inverse for every trial (rows of B are coefficient draws).
.inverter_amostras <- function(ajuste, B, y) {
  if (.grau(ajuste) == 1L) return((y - B[, 1]) / B[, 2])
  rng <- range(ajuste$dados$.x)
  sentido <- sign(.prever(ajuste, rng[2]) - .prever(ajuste, rng[1]))
  a <- B[, 3]; b <- B[, 2]; c0 <- B[, 1] - y
  disc <- b^2 - 4 * a * c0
  # At the root r = (-b + s*sqrt(disc)) / (2a) the slope is s*sqrt(disc), so the
  # root on the branch with the calibration's direction has s = sentido.
  x <- (-b + sentido * sqrt(pmax(disc, 0))) / (2 * a)
  x[disc < 0] <- NA_real_
  lin <- abs(a) < sqrt(.Machine$double.eps) * pmax(abs(b), 1)
  x[lin] <- -c0[lin] / b[lin]
  x
}
