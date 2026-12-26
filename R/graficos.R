#' Plot an analytical calibration diagram
#'
#' Draws individual data, centroids, fitted line and 95% prediction limits in
#' the visual language of the metrology article supplied for this project.
#'
#' @param ajuste A `valcurva_fit` object.
#' @param nivel Confidence level for prediction limits.
#' @param modelo_sinal Signal-variance model used for the limits; see
#'   [retrocalcular_concentracao()]. For WLS the limits widen where the
#'   signal variance is larger.
#' @param ... Graphical parameters passed to [graphics::plot()].
#' @return Invisibly, a data frame used to draw the prediction curves.
#' @export
grafico_calibracao <- function(ajuste, nivel = .95, modelo_sinal = c("pesos", "dp_linear"), ...) {
  if (!inherits(ajuste, "valcurva_fit")) .valcurva_abort("`ajuste` must be a `valcurva_fit` object.")
  modelo_sinal <- match.arg(modelo_sinal)
  pal <- .valcurva_palette(); d <- ajuste$dados
  xs <- seq(min(d$.x), max(d$.x), length.out = 200)
  fit <- .prever(ajuste, xs); X <- .matriz_x(xs, .grau(ajuste))
  se2_fit <- rowSums((X %*% .covariancia(ajuste)) * X)
  critical <- stats::qt((1 + nivel) / 2, stats::df.residual(ajuste$modelo))
  half_width <- critical * sqrt(.variancia_sinal(ajuste, xs, modelo_sinal) + se2_fit)
  pred <- cbind(fit = fit, lwr = fit - half_width, upr = fit + half_width)
  graphics::plot(d$.x, d$.y, pch = 1, col = pal$data, xlab = "Concentration", ylab = "Instrumental response", ...)
  cent <- stats::aggregate(.y ~ .x, d, mean)
  graphics::points(cent$.x, cent$.y, pch = 3, col = pal$data, lwd = 1.5)
  graphics::lines(xs, pred[, "fit"], col = pal$line, lwd = 2)
  graphics::lines(xs, pred[, "lwr"], col = pal$band, lwd = 1.4, lty = 2)
  graphics::lines(xs, pred[, "upr"], col = pal$band, lwd = 1.4, lty = 2)
  co <- unname(stats::coef(ajuste$modelo))
  eq <- if (.grau(ajuste) == 1L) sprintf("%s: y = %.5g + %.5g x", toupper(ajuste$metodo), co[1], co[2]) else
    sprintf("%s: y = %.5g + %.5g x + %.5g x2", toupper(ajuste$metodo), co[1], co[2], co[3])
  graphics::legend("topleft", bty = "n", cex = .82,
    legend = c("Data", "Centroid", eq,
               sprintf("%.0f%% prediction limits (dashed)", 100 * nivel)),
    col = c(pal$data, pal$data, pal$line, pal$band), pch = c(1, 3, NA, NA),
    lty = c(NA, NA, 1, 2), lwd = c(NA, NA, 2, 1.4))
  invisible(data.frame(concentracao = xs, ajuste = pred[, "fit"], inferior = pred[, "lwr"], superior = pred[, "upr"]))
}

#' Plot instrumental-response variability by concentration
#' @param ajuste A `valcurva_fit` object.
#' @return Invisibly, the level summary.
#' @export
grafico_variancia <- function(ajuste) {
  if (!inherits(ajuste, "valcurva_fit")) .valcurva_abort("`ajuste` must be a `valcurva_fit` object.")
  s <- ajuste$diagnosticos$resumo_niveis; pal <- .valcurva_palette()
  ymax <- max(s$dp_sinal, na.rm = TRUE)
  graphics::plot(s$concentracao, s$dp_sinal, pch = 21, bg = "white", col = pal$data,
                 ylim = c(0, ymax * 1.2 + .Machine$double.eps),
                 xlab = "Concentration", ylab = "Signal standard deviation")
  graphics::arrows(s$concentracao, pmax(0, s$dp_sinal - 0.5 * s$dp_sinal), s$concentracao,
                   s$dp_sinal + 0.5 * s$dp_sinal, angle = 90, code = 3, length = .04, col = "#666666")
  if (sum(is.finite(s$dp_sinal)) >= 2L) graphics::abline(stats::lm(dp_sinal ~ concentracao, s), col = pal$data, lwd = 2)
  invisible(s)
}

#' Plot standardized residuals against concentration
#' @param ajuste A `valcurva_fit` object.
#' @return Invisibly, residual diagnostic data.
#' @export
grafico_residuos <- function(ajuste) {
  if (!inherits(ajuste, "valcurva_fit")) .valcurva_abort("`ajuste` must be a `valcurva_fit` object.")
  z <- ajuste$diagnosticos$influencia; pal <- .valcurva_palette()
  graphics::plot(z$concentracao, z$residuo_padronizado, pch = 19, col = pal$data,
                 xlab = "Concentration", ylab = "Standardized residual")
  graphics::abline(h = 0, lty = 2, col = pal$zero)
  graphics::abline(h = c(-2, 2), lty = 3, col = "#888888")
  if (length(unique(z$concentracao)) >= 4L) graphics::lines(stats::lowess(z$concentracao, z$residuo_padronizado), col = pal$data, lty = 3, lwd = 2)
  invisible(z)
}

#' Plot a normal Q-Q graph with a simulation envelope for residuals
#'
#' @param ajuste A `valcurva_fit` object.
#' @param nivel Envelope coverage level.
#' @param simulacoes Number of normal samples used to build the envelope.
#' @param semente Optional seed for a reproducible envelope.
#' @return Invisibly, data used to construct the graph.
#' @export
grafico_qq <- function(ajuste, nivel = .95, simulacoes = 999L, semente = NULL) {
  if (!inherits(ajuste, "valcurva_fit")) .valcurva_abort("`ajuste` must be a `valcurva_fit` object.")
  if (!is.null(semente)) set.seed(semente)
  r <- sort(stats::rstandard(ajuste$modelo)); n <- length(r)
  if (n < 3L) .valcurva_abort("The Q-Q plot requires at least three residuals.")
  p <- stats::ppoints(n); teorico <- stats::qnorm(p)
  sim <- replicate(simulacoes, sort(stats::rnorm(n)))
  alpha <- (1 - nivel) / 2
  env <- t(apply(sim, 1, stats::quantile, probs = c(alpha, 1 - alpha), names = FALSE))
  graphics::plot(teorico, r, pch = 19, col = .valcurva_palette()$data,
                 xlab = "Theoretical normal quantiles", ylab = "Standardized residuals")
  graphics::lines(teorico, env[, 1], lty = 2, col = .valcurva_palette()$band)
  graphics::lines(teorico, env[, 2], lty = 2, col = .valcurva_palette()$band)
  graphics::abline(stats::lm(r ~ teorico), col = .valcurva_palette()$line, lwd = 2)
  invisible(data.frame(quantil_teorico = teorico, residuo = r, envelope_inferior = env[, 1], envelope_superior = env[, 2]))
}

#' Plot Cook's distance and leverage against their screening limits
#' @param ajuste A `valcurva_fit` object.
#' @return Invisibly, the influence diagnostics.
#' @export
grafico_influencia <- function(ajuste) {
  if (!inherits(ajuste, "valcurva_fit")) .valcurva_abort("`ajuste` must be a `valcurva_fit` object.")
  z <- ajuste$diagnosticos$influencia; n <- nrow(z); p <- length(stats::coef(ajuste$modelo))
  old <- graphics::par("mfrow"); on.exit(graphics::par(old), add = TRUE)
  graphics::par(mfrow = c(1, 2))
  graphics::plot(seq_len(n), z$cook, pch = 19, xlab = "Observation", ylab = "Cook's distance")
  graphics::abline(h = 4 / n, lty = 2, col = .valcurva_palette()$band)
  graphics::plot(seq_len(n), z$alavancagem, pch = 19, xlab = "Observation", ylab = "Leverage")
  graphics::abline(h = 2 * p / n, lty = 2, col = .valcurva_palette()$band)
  invisible(z)
}

#' Plot inverse prediction uncertainty over the calibration range
#' @param ajuste A `valcurva_fit` object.
#' @param k Numeric vector of numbers of replicate measurements.
#' @param modelo_sinal Signal-variance model; see [retrocalcular_concentracao()].
#'   The curve uses the same propagation as the back-calculation, so for WLS
#'   it follows the weight model across the range.
#' @return Invisibly, plotted uncertainty data.
#' @export
grafico_incerteza_predicao <- function(ajuste, k = c(1, 2, 3, 4, 9, 16), modelo_sinal = c("pesos", "dp_linear")) {
  if (!inherits(ajuste, "valcurva_fit")) .valcurva_abort("`ajuste` must be a `valcurva_fit` object.")
  modelo_sinal <- match.arg(modelo_sinal)
  old <- graphics::par(c("mar", "xpd")); on.exit(graphics::par(old), add = TRUE)
  graphics::par(mar = graphics::par("mar") + c(0, 0, 2.2, 0), xpd = NA)
  d <- ajuste$dados; xs <- seq(min(d$.x), max(d$.x), length.out = 200)
  cols <- grDevices::hcl.colors(length(k), "Dynamic")
  var_y <- .variancia_sinal(ajuste, xs, modelo_sinal)
  all <- do.call(rbind, lapply(k, function(ki) {
    data.frame(concentracao = xs, k = ki, u = .propagar(ajuste, xs, sqrt(var_y / ki))$u)
  }))
  ylim <- range(all$u)
  graphics::plot(NA, xlim = range(xs), ylim = ylim, xlab = "Concentration", ylab = "Standard uncertainty of concentration")
  for (i in seq_along(k)) {
    z <- all[all$k == k[i], ]; graphics::lines(z$concentracao, z$u, col = cols[i], lwd = 2)
  }
  graphics::legend("top", inset = c(0, -0.32), legend = paste0("K=", k),
                   col = cols, lty = 1, lwd = 2, bty = "n", ncol = min(3, length(k)), xpd = NA)
  invisible(all)
}

#' Create the six-panel calibration figure
#' @param ajuste A `valcurva_fit` object.
#' @param k Replicate counts for the uncertainty panel.
#' @return Invisibly, `ajuste`.
#' @export
painel_calibracao <- function(ajuste, k = c(1, 2, 3, 4, 9, 16)) {
  old <- graphics::par(c("mfrow", "mar", "oma")); on.exit(graphics::par(old), add = TRUE)
  graphics::par(mfrow = c(3, 2), mar = c(4, 4, 2, 1), oma = c(0, 0, 1, 0))
  grafico_calibracao(ajuste, main = sprintf("Calibration curve (%s)", toupper(ajuste$metodo)))
  grafico_variancia(ajuste); graphics::title("Variance per level")
  grafico_residuos(ajuste); graphics::title("Residual diagnostics")
  grafico_qq(ajuste, simulacoes = 399L, semente = 1); graphics::title("Q-Q with normal envelope")
  grafico_incerteza_predicao(ajuste, k = k); graphics::title("Prediction uncertainty")
  graphics::plot(seq_len(nrow(ajuste$dados)), ajuste$diagnosticos$influencia$cook, pch = 19,
                 xlab = "Observation", ylab = "Cook's distance")
  graphics::abline(h = 4 / nrow(ajuste$dados), lty = 2, col = .valcurva_palette()$band)
  graphics::title("Influence: Cook's distance")
  invisible(ajuste)
}
