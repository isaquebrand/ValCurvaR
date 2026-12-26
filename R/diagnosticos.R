#' Calculate calibration-curve diagnostics
#'
#' @param ajuste An object returned by [ajustar_curva()].
#' @return A named list of diagnostic results.
#' @export
diagnosticar_curva <- function(ajuste) {
  if (!inherits(ajuste, "valcurva_fit")) .valcurva_abort("`ajuste` must be a `valcurva_fit` object.")
  data <- ajuste$dados
  fit <- ajuste$modelo
  n <- nrow(data); k <- length(unique(data$.x))
  residuals <- stats::residuals(fit)
  # Weighted (Pearson-type) residuals: identical to the raw residuals for OLS,
  # and the ones whose distribution the WLS model assumes to be homogeneous.
  residuals_w <- stats::weighted.residuals(fit)
  h <- stats::hatvalues(fit)
  sigma <- sqrt(sum(residuals^2) / stats::df.residual(fit))
  standardized <- stats::rstandard(fit)
  studentized <- stats::rstudent(fit)
  cooks <- stats::cooks.distance(fit)
  dffits <- stats::dffits(fit)
  dfbetas <- stats::dfbetas(fit)
  p <- length(stats::coef(fit))
  bf <- .brown_forsythe(data$.y, data$.x)
  bp <- .breusch_pagan(fit)
  gq <- .goldfeld_quandt(fit)
  cochran <- .cochran_test(data$.y, data$.x)
  grubbs <- .grubbs_test(residuals_w)
  lof <- .lack_of_fit(fit, data)
  quadratic <- if (.grau(ajuste) == 1L) .mandel_test(fit, data) else
    list(disponivel = FALSE, p_valor = NA_real_, mensagem = "The Mandel test compares a straight line with a parabola; the model is already quadratic.")
  normality <- .normality_tests(residuals_w)
  pesos_chi2 <- .qui_quadrado_pesos(ajuste)
  independence <- .independence_tests(fit)
  list(
    resumo_niveis = .level_summary(data),
    homocedasticidade = bf,
    breusch_pagan = bp,
    goldfeld_quandt = gq,
    cochran = cochran,
    grubbs = grubbs,
    falta_ajuste = lof,
    mandel = quadratic,
    ajuste_pesos = pesos_chi2,
    influencia = data.frame(concentracao = data$.x, sinal = data$.y,
                             residuo = residuals, residuo_ponderado = residuals_w,
                             residuo_padronizado = standardized,
                             residuo_studentizado = studentized, alavancagem = h,
                             cook = cooks, dffits = dffits,
                             dfbeta_intercepto = dfbetas[, 1], dfbeta_inclinacao = dfbetas[, 2],
                             flag_cook = cooks > 4 / n, flag_alavancagem = h > 2 * p / n,
                             flag_dffits = abs(dffits) > 2 * sqrt(p / n),
                             flag_dfbeta = apply(abs(dfbetas), 1, max) > 2 / sqrt(n),
                             flag_studentizado = abs(studentized) > stats::qt(.975, stats::df.residual(fit))),
    normalidade = normality,
    independencia = independence,
    avisos = .diagnostic_messages(bf, bp, gq, cochran, grubbs, lof, quadratic, cooks, studentized, n,
                                  pesos_chi2, p)
  )
}

.normality_tests <- function(residuals) {
  n <- length(residuals)
  unavailable <- list(disponivel = FALSE, mensagem = "Sample too small for the test.")
  shapiro <- if (n >= 3L && n <= 5000L) stats::shapiro.test(residuals) else unavailable
  ad <- if (n >= 8L) nortest::ad.test(residuals) else unavailable
  ks <- if (n >= 5L) nortest::lillie.test(residuals) else unavailable
  list(shapiro_wilk = shapiro, anderson_darling = ad, kolmogorov_smirnov_lilliefors = ks,
       ryan_joiner = .ryan_joiner_test(residuals))
}

.ryan_joiner_test <- function(x, alpha = .05) {
  n <- length(x)
  if (n < 4L) return(list(disponivel = FALSE, mensagem = "Ryan-Joiner requires at least four residuals."))
  p <- (seq_len(n) - 3 / 8) / (n + 1 / 4)
  estatistica <- stats::cor(sort(x), stats::qnorm(p))
  crit <- 1.0063 - .1288 / sqrt(n) - .6118 / n + 1.3505 / n^2
  list(disponivel = TRUE, estatistica = estatistica, valor_critico_5_percentual = crit,
       p_valor = .rj_p_value(estatistica, n), rejeita_normalidade = estatistica < crit,
       metodo = "Ryan-Joiner (normal correlation approximation)")
}

.rj_p_value <- function(r, n) {
  crit <- c(
    `0.10` = 1.0071 - .1371 / sqrt(n) - .3682 / n + .7780 / n^2,
    `0.05` = 1.0063 - .1288 / sqrt(n) - .6118 / n + 1.3505 / n^2,
    `0.01` = .9963 - .0211 / sqrt(n) - 1.4106 / n + 3.1791 / n^2
  )
  if (r > crit[1]) return("> 0.10")
  if (r < crit[3]) return("< 0.01")
  unname(stats::approx(x = rev(crit), y = c(.10, .05, .01), xout = r)$y)
}

.breusch_pagan <- function(fit) {
  z <- tryCatch(lmtest::bptest(fit), error = function(e) e)
  if (inherits(z, "error")) return(list(disponivel = FALSE, mensagem = conditionMessage(z)))
  list(disponivel = TRUE, estatistica = unname(z$statistic), gl = unname(z$parameter), p_valor = z$p.value)
}

.goldfeld_quandt <- function(fit) {
  z <- tryCatch(lmtest::gqtest(fit, fraction = .2), error = function(e) e)
  if (inherits(z, "error")) return(list(disponivel = FALSE, mensagem = conditionMessage(z)))
  list(disponivel = TRUE, estatistica = unname(z$statistic), gl = unname(z$parameter), p_valor = z$p.value)
}

.cochran_test <- function(y, x) {
  groups <- split(y, x); sizes <- lengths(groups)
  if (length(groups) < 2L || any(sizes < 2L) || length(unique(sizes)) != 1L)
    return(list(disponivel = FALSE, mensagem = "Cochran requires at least two levels with the same number of replicates."))
  vars <- vapply(groups, stats::var, numeric(1)); q <- max(vars) / sum(vars)
  k <- length(groups); gl <- sizes[1] - 1L
  critical <- function(alpha) { f <- stats::qf(1 - alpha / k, gl, (k - 1) * gl); f / (f + k - 1) }
  p <- tryCatch(stats::uniroot(function(a) critical(a) - q, c(1e-8, .999999))$root, error = function(e) NA_real_)
  list(disponivel = TRUE, estatistica = q, gl = gl, p_valor_aproximado = p,
       valor_critico_5_percentual = critical(.05), variancias_por_nivel = vars)
}

.grubbs_test <- function(residuals) {
  if (length(residuals) < 3L) return(list(disponivel = FALSE, mensagem = "Grubbs requires at least three residuals."))
  z <- outliers::grubbs.test(residuals, type = 10, opposite = FALSE)
  indice <- which.max(abs(residuals - mean(residuals)))
  list(disponivel = TRUE, estatistica = unname(z$statistic[[1]]), p_valor = unname(z$p.value),
       observacao = indice, residuo = residuals[indice], alternativa = z$alternative,
       nota = "Result for investigation; do not exclude observations automatically.")
}

.independence_tests <- function(fit) {
  n <- length(stats::residuals(fit))
  dw <- tryCatch(lmtest::dwtest(fit), error = function(e) e)
  bg <- tryCatch(lmtest::bgtest(fit, order = min(2L, max(1L, floor(n / 3L)))), error = function(e) e)
  make <- function(z) if (inherits(z, "error")) list(disponivel = FALSE, mensagem = conditionMessage(z)) else
    list(disponivel = TRUE, estatistica = unname(z$statistic), gl = unname(z$parameter), p_valor = z$p.value, alternativa = z$alternative)
  list(durbin_watson = make(dw), breusch_godfrey = make(bg))
}

.level_summary <- function(data) {
  split_y <- split(data$.y, data$.x)
  data.frame(concentracao = as.numeric(names(split_y)), n = lengths(split_y),
             media_sinal = vapply(split_y, mean, numeric(1)),
             dp_sinal = vapply(split_y, stats::sd, numeric(1)),
             cv_percentual = 100 * vapply(split_y, stats::sd, numeric(1)) /
               vapply(split_y, mean, numeric(1)), row.names = NULL)
}

.brown_forsythe <- function(y, x) {
  group <- as.factor(x)
  if (any(table(group) < 2L)) return(list(disponivel = FALSE, p_valor = NA_real_,
                                          mensagem = "At least two replicates per level are required."))
  z <- abs(y - stats::ave(y, group, FUN = stats::median))
  fit <- stats::lm(z ~ group)
  tab <- stats::anova(fit)
  list(disponivel = TRUE, estatistica = unname(tab$`F value`[1]),
       gl1 = unname(tab$Df[1]), gl2 = unname(tab$Df[2]), p_valor = unname(tab$`Pr(>F)`[1]))
}

.lack_of_fit <- function(fit, data) {
  counts <- table(data$.x)
  if (!any(counts > 1L)) return(list(disponivel = FALSE, p_valor = NA_real_,
                                      mensagem = "Lack of fit requires replicates."))
  k <- length(counts); n <- nrow(data)
  ss_pe <- sum(vapply(split(data$.y, data$.x), function(z) sum((z - mean(z))^2), numeric(1)))
  ss_res <- sum(stats::residuals(fit)^2)
  w <- if (is.null(fit$weights)) rep(1, n) else fit$weights
  if (!is.null(fit$weights)) {
    # Weighted pure error: deviations from the weighted level means.
    ss_pe <- sum(vapply(split(seq_len(n), data$.x), function(i)
      sum(w[i] * (data$.y[i] - stats::weighted.mean(data$.y[i], w[i]))^2), numeric(1)))
    ss_res <- sum(w * stats::residuals(fit)^2)
  }
  ss_lof <- max(0, ss_res - ss_pe)
  df_lof <- k - length(stats::coef(fit)); df_pe <- n - k
  if (df_lof <= 0L || df_pe <= 0L || ss_pe == 0) return(list(disponivel = FALSE, p_valor = NA_real_,
    mensagem = "Not enough degrees of freedom or pure error for lack of fit."))
  f <- (ss_lof / df_lof) / (ss_pe / df_pe)
  list(disponivel = TRUE, ss_erro_puro = ss_pe, ss_falta_ajuste = ss_lof,
       gl_falta_ajuste = df_lof, gl_erro_puro = df_pe, estatistica = f,
       p_valor = stats::pf(f, df_lof, df_pe, lower.tail = FALSE))
}

.mandel_test <- function(fit, data) {
  if (length(unique(data$.x)) < 4L) return(list(disponivel = FALSE, p_valor = NA_real_))
  quad <- stats::lm(.y ~ .x + I(.x^2), data = data, weights = fit$weights)
  tab <- stats::anova(fit, quad)
  list(disponivel = TRUE, estatistica = unname(tab$F[2]), p_valor = unname(tab$`Pr(>F)`[2]),
       modelo_quadratico = quad)
}

.qui_quadrado_pesos <- function(ajuste) {
  fit <- ajuste$modelo
  if (ajuste$metodo != "wls") return(list(disponivel = FALSE, mensagem = "Applies only to weighted fits."))
  chi2 <- sum(fit$weights * stats::residuals(fit)^2); gl <- stats::df.residual(fit)
  list(disponivel = TRUE, qui_quadrado = chi2, gl = gl, razao = chi2 / gl,
       p_valor = stats::pchisq(chi2, gl, lower.tail = FALSE),
       nota = "With inverse-variance weights the ratio should be close to 1.")
}

.diagnostic_messages <- function(bf, bp, gq, cochran, grubbs, lof, mandel, cooks, studentized, n,
                                 pesos_chi2 = list(disponivel = FALSE), p = 2L) {
  result <- character()
  if (isTRUE(bf$disponivel) && is.finite(bf$p_valor) && bf$p_valor < .05)
    result <- c(result, "There is evidence of heteroscedasticity; compare OLS and WLS.")
  if (isTRUE(bp$disponivel) && bp$p_valor < .05) result <- c(result, "Breusch-Pagan indicates non-constant variance.")
  if (isTRUE(gq$disponivel) && gq$p_valor < .05) result <- c(result, "Goldfeld-Quandt indicates variance changing with concentration.")
  if (isTRUE(cochran$disponivel) && is.finite(cochran$p_valor_aproximado) && cochran$p_valor_aproximado < .05) result <- c(result, "Cochran indicates a disproportionately high level variance.")
  if (isTRUE(grubbs$disponivel) && is.finite(grubbs$p_valor) && grubbs$p_valor < .05) result <- c(result, "Grubbs indicates an extreme residual; investigate the cause before any exclusion.")
  if (isTRUE(lof$disponivel) && is.finite(lof$p_valor) && lof$p_valor < .05)
    result <- c(result, "There is evidence of lack of fit; investigate the range or the curvature.")
  if (isTRUE(mandel$disponivel) && is.finite(mandel$p_valor) && mandel$p_valor < .05)
    result <- c(result, "The quadratic term improves the fit; do not approve linearity without investigation.")
  if (any(cooks > 4 / n, na.rm = TRUE))
    result <- c(result, "There are influential observations; investigate them before excluding any data.")
  if (isTRUE(pesos_chi2$disponivel) && is.finite(pesos_chi2$p_valor) && pesos_chi2$p_valor < .05)
    result <- c(result, sprintf("The weighted scatter (chi-square/df = %.2f) is not compatible with the weights; with absolute-weight covariance the uncertainties are underestimated.", pesos_chi2$razao))
  if (any(abs(studentized) > stats::qt(.975, max(1, n - p)), na.rm = TRUE)) result <- c(result, "There are extreme studentized residuals; confirm the metrological cause before any decision.")
  if (!length(result)) "No automatic alert was raised; check the plots visually." else result
}
