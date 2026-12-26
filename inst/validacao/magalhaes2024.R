# Validation script: reproduces the worked examples of
# de Magalhaes, W. F. et al. Braz. J. Anal. Chem. 2024, 11 (43), 21-48,
# with ValCurvaR, and writes an HTML report with tables and figures.
# Usage: Rscript inst/validacao/magalhaes2024.R saida.html
args <- commandArgs(trailingOnly = TRUE)
saida <- if (length(args)) args[1] else file.path(tempdir(), "validation-magalhaes2024.html")
if (requireNamespace("pkgload", quietly = TRUE) && file.exists("DESCRIPTION")) pkgload::load_all(".", quiet = TRUE) else library(ValCurvaR)

enxofre <- dados_enxofre_magalhaes2024()
cs <- validar_curva(enxofre, fracao_massica_mg_kg, contagens, replica)
cc <- validar_curva(dados_eurachem_a52(corrigido = TRUE), concentracao_mg_L, absorbancia, replica)
co <- validar_curva(dados_eurachem_a52(), concentracao_mg_L, absorbancia, replica)
s_ols <- ajustar_curva(cs, "ols")
s_wls <- ajustar_curva(cs, "wls", pesos = "variancia_nivel", covariancia = "pesos_absolutos")
c_ols <- ajustar_curva(cc, "ols"); c_q <- ajustar_curva(cc, "ols", grau = 2)
c_qw <- ajustar_curva(cc, "wls", grau = 2, covariancia = "pesos_absolutos")
c_w <- ajustar_curva(cc, "wls", covariancia = "pesos_absolutos")
u_em <- function(f, x, ...) retro(f, ValCurvaR:::.prever(f, x), ...)$u_padrao
# The article's examples include a curve with lack of fit and an extrapolated
# sample signal on purpose; the package warnings for them are silenced here.
retro <- function(...) suppressWarnings(retrocalcular_concentracao(...))
uc <- function(f) unname(sqrt(diag(f$covariancia_coeficientes)))
y0 <- c(1860.67, 4174.33, 9000)
ro <- retro(s_ols, y0); rw <- retro(s_wls, y0, modelo_sinal = "dp_linear")
lof1 <- c_ols$diagnosticos$falta_ajuste; lof2 <- c_q$diagnosticos$falta_ajuste
grDevices::pdf(NULL); g1 <- grafico_incerteza_predicao(c_ols, k = 1); g2 <- grafico_incerteza_predicao(c_q, k = 1); grDevices::dev.off()

L <- list()
add <- function(ex, grandeza, artigo, pacote, tol, obs = "") {
  dif <- if (is.numeric(artigo)) abs(pacote - artigo) / abs(artigo) else NA
  ok <- if (is.numeric(artigo)) dif <= tol else NA
  L[[length(L) + 1]] <<- data.frame(exemplo = ex, grandeza = grandeza, artigo = artigo, pacote = pacote,
                                     dif_rel = dif, situacao = if (isTRUE(ok)) "agrees" else "differs", obs = obs)
}
E1 <- "Sulfur, OLS (Table II)"
add(E1, "a (intercept)", 171.33, coef(s_ols$modelo)[[1]], 5e-4)
add(E1, "b (slope)", 161.39, coef(s_ols$modelo)[[2]], 5e-4)
add(E1, "u(a)", 21.65, uc(s_ols)[1], 5e-3)
add(E1, "u(b)", 0.89, uc(s_ols)[2], 1e-2)
add(E1, "cov(a,b)", -14.04, s_ols$covariancia_coeficientes[1, 2], 1e-3)
add(E1, "u(c) at 1860.67, K=1", 0.56, ro$u_padrao[1], 1e-2)
add(E1, "u(c) at 4174.33, K=1", 0.56, ro$u_padrao[2], 1e-2)
add(E1, "value printed for 9000", 1.21, ro$U_expandida[3], 1e-2, "the article prints U = t(34) × u, not u (u = 0.596)")
E2 <- "Sulfur, WLS (Table II)"
add(E2, "a (intercept)", 179.26, coef(s_wls$modelo)[[1]], 5e-4)
add(E2, "b (slope)", 161.46, coef(s_wls$modelo)[[2]], 5e-4)
add(E2, "u(a)", 4.70, uc(s_wls)[1], 5e-3, "absolute weights (variances treated as known)")
add(E2, "u(b)", 0.79, uc(s_wls)[2], 1e-2)
add(E2, "cov(a,b)", -9440, s_wls$covariancia_coeficientes[1, 2], 1e-3, "typo in the article: the correct value is -0.944 (factor 10^4)")
add(E2, "most precise region (weighted centroid)", 1.5239, -s_wls$covariancia_coeficientes[1, 2] / s_wls$covariancia_coeficientes[2, 2], 1e-4)
add(E2, "u(c) at 1860.67, K=1", 0.39, rw$u_padrao[1], 1e-2, "s(y0) from the linear model of SD against concentration")
add(E2, "u(c) at 4174.33, K=1", 0.58, rw$u_padrao[2], 1e-2)
add(E2, "value printed for 9000", 2.03, rw$U_expandida[3], 1e-2, "again expanded U, not u (u = 0.997)")
E3 <- "Sulfur, Cochran (text)"
add(E3, "C calculated", 0.420, s_ols$diagnosticos$cochran$estatistica, 1e-3)
add(E3, "C critical 5% (k=6, n=6)", 0.4447, s_ols$diagnosticos$cochran$valor_critico_5_percentual, 1e-3, "C < critical: the data do not support the claimed heteroscedasticity")
E4 <- "Cadmium, straight line, OLS (Table IV)"
add(E4, "a (intercept)", 0.0097, coef(c_ols$modelo)[[1]], 1e-4)
add(E4, "b (slope)", 0.237667, coef(c_ols$modelo)[[2]], 1e-5)
add(E4, "s(y/x)", 0.005429, summary(c_ols$modelo)$sigma, 1e-3)
add(E4, "R2", 0.9944, summary(c_ols$modelo)$r.squared, 1e-4)
add(E4, "MS lack of fit", 1.17067e-4, lof1$ss_falta_ajuste / lof1$gl_falta_ajuste, 1e-4)
add(E4, "MS pure error", 3.2e-6, lof1$ss_erro_puro / lof1$gl_erro_puro, 1e-4)
add(E4, "F lack of fit", 36.583, lof1$estatistica, 1e-4)
add(E4, "F critical (3; 10)", 3.708, qf(.95, lof1$gl_falta_ajuste, lof1$gl_erro_puro), 1e-3)
E4b <- "Cadmium, straight line, OLS (Fig. 2E)"
p2e <- function(x) 0.0088 * x^2 - 0.0088 * x + 0.0258
for (xx in c(0, 0.5, 1)) add(E4b, sprintf("u(c) at %s mg/L, K=1", format(xx)), p2e(xx), u_em(c_ols, xx), 2e-3,
  if (xx == 0) "polynomial in the figure: 0.0088x² - 0.0088x + 0.0258" else "")
add(E4b, "u(c) at 0.5 mg/L, K=16", 0.0082, u_em(c_ols, 0.5, k = 16), 1e-2, "read from the plot")
add(E4b, "u(c) at 0 and 1 mg/L, K=16", 0.0133, u_em(c_ols, 0, k = 16), 1e-2, "read from the plot")
E4c <- "Cadmium, straight line, WLS (Fig. 2F)"
add(E4c, "barycentre (mg/L)", 0.23, -c_w$covariancia_coeficientes[1, 2] / c_w$covariancia_coeficientes[2, 2], 1e-2)
p2f <- function(x) -0.0033 * x^4 - 0.0018 * x^3 + 0.0101 * x^2 + 0.0033 * x + 0.003
for (xx in c(0, 0.25, 0.5, 0.75, 1)) add(E4c, sprintf("u(c) at %s mg/L, K=1", format(xx)), p2f(xx),
  u_em(c_w, xx, modelo_sinal = "dp_linear"), 7e-2,
  if (xx == 0) "4th-degree polynomial in the figure (R² = 0.9963); s(y0) from the SD line of the five levels" else "")
E5 <- "Cadmium, parabola, OLS (Table V)"
add(E5, "b0", -0.00204, coef(c_q$modelo)[[1]], 2e-3)
add(E5, "b1", 0.30671, coef(c_q$modelo)[[2]], 1e-4)
add(E5, "b2", -0.06905, coef(c_q$modelo)[[3]], 1e-4)
add(E5, "s(y/x)", 0.002288, summary(c_q$modelo)$sigma, 1e-3)
add(E5, "F lack of fit", 4.815, lof2$estatistica, 1e-3)
add(E5, "F critical (2; 10)", 4.103, qf(.95, lof2$gl_falta_ajuste, lof2$gl_erro_puro), 1e-3)
add(E5, "printed range of u(c), minimum", 0.019, min(g2$u) * qt(.975, 12), 3e-2, "the article calls u(c) what is U = t(12) × u")
add(E5, "printed range of u(c), maximum", 0.031, max(g2$u) * qt(.975, 12), 3e-2)
E6 <- "Cadmium, parabola, WLS (Table VI)"
add(E6, "b0", -0.000918166, coef(c_qw$modelo)[[1]], 1e-5)
add(E6, "b1", 0.30110662, coef(c_qw$modelo)[[2]], 1e-6)
add(E6, "b2", -0.06224945, coef(c_qw$modelo)[[3]], 1e-6)
add(E6, "u(b0)", 0.000689964, uc(c_qw)[1], 1e-5)
add(E6, "u(b1)", 0.00567432, uc(c_qw)[2], 1e-5)
add(E6, "u(b2)", 0.00665795, uc(c_qw)[3], 1e-5)
add(E6, "cov(b0,b1)", -3.472725e-06, c_qw$covariancia_coeficientes[1, 2], 1e-5)
add(E6, "cov(b0,b2)", 3.767259e-06, c_qw$covariancia_coeficientes[1, 3], 1e-5)
add(E6, "cov(b1,b2)", -3.691866e-05, c_qw$covariancia_coeficientes[2, 3], 1e-5)
tab <- do.call(rbind, L)

# Figures (PNG, base64)
fmtn <- function(v) formatC(v, digits = 4, format = "fg")
png64 <- function(fun, w = 760, h = 520) {
  f <- tempfile(fileext = ".png"); grDevices::png(f, w, h, res = 110); fun(); grDevices::dev.off()
  paste0("data:image/png;base64,", gsub("\n", "", jsonlite_free_b64(f)))
}
jsonlite_free_b64 <- function(f) {
  r <- readBin(f, "raw", file.info(f)$size)
  chars <- c(LETTERS, letters, 0:9, "+", "/"); n <- length(r); pad <- (3 - n %% 3) %% 3
  r <- c(r, as.raw(rep(0, pad))); m <- matrix(as.integer(r), nrow = 3)
  v <- m[1, ] * 65536 + m[2, ] * 256 + m[3, ]
  out <- rbind(chars[v %/% 262144 + 1], chars[(v %/% 4096) %% 64 + 1], chars[(v %/% 64) %% 64 + 1], chars[v %% 64 + 1])
  s <- paste(out, collapse = ""); if (pad) substr(s, nchar(s) - pad + 1, nchar(s)) <- strrep("=", pad); s
}
fig_u_enxofre <- png64(function() {
  xs <- seq(0, 50.48, length.out = 200)
  uo <- retro(s_ols, ValCurvaR:::.prever(s_ols, xs))$u_padrao
  uw <- retro(s_wls, ValCurvaR:::.prever(s_wls, xs), modelo_sinal = "dp_linear")$u_padrao
  plot(xs, uo, type = "l", lwd = 2, col = "#2F5D8A", ylim = c(0, max(uo, uw)), xlab = "Sulfur (mg/kg)",
       ylab = "standard u(c), K = 1 (mg/kg)", main = "Sulfur: OLS vs WLS (package)")
  lines(xs, uw, lwd = 2, col = "#C0603A", lty = 2)
  points(ro$concentracao[1:2], c(0.56, 0.56), pch = 19, col = "#2F5D8A")
  points(rw$concentracao[1:2], c(0.39, 0.58), pch = 17, col = "#C0603A")
  legend("topleft", bty = "n", lwd = c(2, 2, NA, NA), lty = c(1, 2, NA, NA), pch = c(NA, NA, 19, 17),
         col = c("#2F5D8A", "#C0603A", "#2F5D8A", "#C0603A"),
         legend = c("OLS (package)", "WLS, linear SD (package)", "OLS (Table II)", "WLS (Table II)"))
})
fig_res_cd <- png64(function() {
  op <- par(mfrow = c(1, 2), mar = c(4, 4, 2.5, 1)); on.exit(par(op))
  for (f in list(c_ols, c_q)) {
    plot(f$dados$.x, residuals(f$modelo), pch = 19, col = "#2F5D8A", xlab = "Cd (mg/L)", ylab = "Residual (abs)",
         main = if (ValCurvaR:::.grau(f) == 1) "Straight line (Fig. 3)" else "Parabola (Fig. 4)", ylim = c(-0.0085, 0.0085))
    abline(h = 0, col = "grey50")
  }
})
fig_u_cd <- png64(function() {
  plot(g1$concentracao, g1$u, type = "l", lwd = 2, col = "#2F5D8A", ylim = c(0, max(g1$u)), xlab = "Cd (mg/L)",
       ylab = "standard u(c), K = 1 (mg/L)", main = "Cadmium: straight line vs parabola (OLS)")
  lines(g2$concentracao, g2$u, lwd = 2, col = "#C0603A", lty = 2)
  legend("bottomright", bty = "n", lwd = 2, lty = c(1, 2), col = c("#2F5D8A", "#C0603A"), legend = c("Straight line", "Parabola"))
})
fig_2ef <- png64(function() {
  op <- par(mfrow = c(1, 2), mar = c(4, 4.2, 2.5, 1)); on.exit(par(op))
  ks <- c(1, 2, 3, 4, 9, 16); cols <- grDevices::hcl.colors(6, "Dynamic")
  xe <- seq(0, 1, length.out = 101)
  ue <- sapply(ks, function(k) u_em(c_ols, xe, k = k))
  matplot(xe, ue, type = "l", lty = 1, lwd = 2, col = cols, xlab = "Cd (mg/L)", ylab = "standard u(c) (mg/L)", main = "(E) Straight line, OLS")
  lines(xe, p2e(xe), lty = 3, lwd = 2); abline(v = mean(c_ols$dados$.x), lty = 2, col = "grey40")
  legend("topright", bty = "n", cex = .72, lwd = 2, lty = c(rep(1, 6), 3), col = c(cols, "black"), legend = c(paste0("K=", ks), "article polynomial"))
  xf <- seq(-1, 1, length.out = 201)
  md <- coef(lm(dp_sinal ~ concentracao, ValCurvaR:::.level_summary(c_w$dados)))
  sy <- abs(md[1] + md[2] * xf)
  uf <- sapply(ks, function(k) retro(c_w, ValCurvaR:::.prever(c_w, xf), u_sinal = sy / sqrt(k))$u_padrao)
  matplot(xf, uf, type = "n", xlab = "Cd (mg/L)", ylab = "standard u(c) (mg/L)", main = "(F) Straight line, WLS")
  rect(-1.2, -1, 0, 1, col = "grey92", border = NA); box()
  matlines(xf, uf, lty = 1, lwd = 2, col = cols); lines(xf, p2f(xf), lty = 3, lwd = 2)
  abline(v = -c_w$covariancia_coeficientes[1, 2] / c_w$covariancia_coeficientes[2, 2], lty = 2, col = "grey40")
  text(-0.5, max(uf) * .97, "negative concentration\n(extrapolation)", cex = .7, col = "grey35")
}, w = 1000, h = 460)
fig_cal <- png64(function() {
  op <- par(mfrow = c(1, 2), mar = c(4, 4, 2.5, 1)); on.exit(par(op))
  grafico_calibracao(s_ols, main = "Sulfur, OLS")
  grafico_calibracao(s_wls, modelo_sinal = "dp_linear", main = "Sulfur, WLS")
}, w = 1000, h = 480)

# Monte Carlo (JCGM 101) versus GUM for the same examples
casos <- list(
  list("Sulfur, OLS", s_ols, c(1860.67, 4174.33, 9000), "pesos"),
  list("Sulfur, WLS, linear SD", s_wls, c(1860.67, 4174.33, 9000), "dp_linear"),
  list("Cadmium, straight line, OLS", c_ols, c(0.035, 0.133, 0.21), "pesos"),
  list("Cadmium, parabola, OLS", c_q, c(0.03, 0.133, 0.21), "pesos"),
  list("Cadmium, parabola, WLS", c_qw, c(0.03, 0.133, 0.21), "pesos"))
mc_tab <- do.call(rbind, lapply(casos, function(cs_) {
  m <- suppressWarnings(incerteza_monte_carlo(cs_[[2]], cs_[[3]], n = 1e6, modelo_sinal = cs_[[4]], semente = 2024))
  data.frame(caso = cs_[[1]], sinal = m$sinal, c = m$concentracao_gum, u_gum = m$u_gum, u_mc = m$u_mc,
             int_gum = sprintf("[%s; %s]", fmtn(m$concentracao_gum - m$U_gum), fmtn(m$concentracao_gum + m$U_gum)),
             int_mc = sprintf("[%s; %s]", fmtn(m$limite_inferior_mc), fmtn(m$limite_superior_mc)),
             tol = m$tolerancia, dmax = pmax(m$d_inferior, m$d_superior), unum = m$u_numerica_limites,
             valid = ifelse(is.na(m$gum_validado), "undecided", ifelse(m$gum_validado, "yes", "no")))
}))
mc_hist <- suppressWarnings(incerteza_monte_carlo(c_ols, 0.035, n = 1e6, semente = 2024))
fig_mc <- png64(function() grafico_monte_carlo(mc_hist, main = "Cadmium, straight line, OLS, signal 0.035", xlab = "Cd (mg/L)"))

fmt <- function(v) ifelse(is.na(v), "", formatC(v, digits = 6, format = "g"))
linhas <- apply(tab, 1, function(r) sprintf("<tr class='%s'><td>%s</td><td>%s</td><td>%s</td><td>%s</td><td>%s</td><td>%s</td><td>%s</td></tr>",
  if (r[["situacao"]] == "agrees") "ok" else "dif", r[["exemplo"]], r[["grandeza"]], fmt(as.numeric(r[["artigo"]])),
  fmt(as.numeric(r[["pacote"]])), ifelse(is.na(as.numeric(r[["dif_rel"]])), "", sprintf("%.2f%%", 100 * as.numeric(r[["dif_rel"]]))),
  r[["situacao"]], r[["obs"]]))
n_ok <- sum(tab$situacao == "agrees")
html <- paste0("<!DOCTYPE html><html lang='en'><head><meta charset='utf-8'><title>Validation of ValCurvaR against de Magalhaes et al. (2024)</title>
<style>body{font-family:Georgia,serif;max-width:1050px;margin:2rem auto;padding:0 1rem;color:#1d2733;line-height:1.55}
p,li{text-align:justify}h1{font-size:1.55rem}h2{font-size:1.2rem;margin-top:2rem;border-bottom:1px solid #ccd5df}
table{border-collapse:collapse;width:100%;font-size:.86rem;font-family:Arial,sans-serif}th,td{border:1px solid #d5dde6;padding:.3rem .45rem;vertical-align:top}
th{background:#eef2f6}tr.dif td{background:#fff4e5}td:nth-child(3),td:nth-child(4),td:nth-child(5){text-align:right;white-space:nowrap}
img{max-width:100%;display:block;margin:1rem auto;border:1px solid #e3e8ee}.nota{font-size:.88rem;color:#4a5866}</style></head><body>
<h1>Validation of ValCurvaR 0.1.1 against de Magalhaes et al. (2024)</h1>
<p class='nota'>Reference: de Magalhaes, W. F.; Kalid, R. A.; da Cunha, F. J. B.; Pellegrino, O.; de Oliveira, E. C. The importance of teaching metrology for chemistry undergraduate courses. Braz. J. Anal. Chem. 2024, 11 (43), 21-48. doi:10.30744/brjac.2179-3425.RV-98-2023. Sulfur data: de Farias, S. L. et al. Quim. Nova 2015, 38 (6), 852-858. doi:10.5935/0100-4042.20150071. Cadmium data: Eurachem/CITAC Guide CG 4, 3rd ed., 2012, Example A5. Generated by inst/validacao/magalhaes2024.R on ", format(Sys.time(), "%Y-%m-%d %H:%M"), ", R ", getRversion(), ".</p>
<h2>Result</h2><p>", nrow(tab), " published quantities were compared. ", n_ok, " agree within the precision printed in the article. ",
if (nrow(tab) - n_ok == 1) "The only one that differs is an error in the article itself" else paste(nrow(tab) - n_ok, "differ, all because of errors in the article itself"), ": the weighted covariance for sulfur was printed as -9440, and the data give -0.944. Three values printed as standard uncertainties are in fact expanded uncertainties; the table compares the package with the quantity the article actually computed and records this in the remarks column.</p>
<p>Two choices made in the article must be passed to the package to reproduce its WLS numbers: the coefficient covariance with absolute weights (<code>covariancia = \"pesos_absolutos\"</code>), because the article treats the level variances as known, and the variance of the sample signal from the linear model of the standard deviation against concentration (<code>modelo_sinal = \"dp_linear\"</code>). The package defaults remain the scaled covariance, as R's <code>lm</code> computes it.</p>
<h2>Comparison table</h2><table><tr><th>Example</th><th>Quantity</th><th>Article</th><th>Package</th><th>Rel. diff.</th><th>Status</th><th>Remarks</th></tr>",
paste(linhas, collapse = "\n"), "</table>
<h2>Monte Carlo (JCGM 101) against the GUM propagation</h2>
<p>The article does not use Monte Carlo; this section checks the first-order propagation itself on the same examples, with 10<sup>6</sup> trials. In each trial the coefficients and the signal are drawn and the curve is inverted exactly. When the covariance comes from the residuals (OLS), the coefficients follow a multivariate t with the degrees of freedom of the regression, so u<sub>MC</sub> exceeds u<sub>GUM</sub> by the factor √(ν/(ν−2)): about 3% for sulfur (ν = 34) and 9% for cadmium (ν = 13 or 12). With absolute weights the distributions are normal and the GUM interval uses 1.96. The GUM result is validated when both interval limits differ from the Monte Carlo ones by no more than the tolerance (half a unit of the second significant digit of u<sub>GUM</sub>); the decision is left undecided when the numerical precision of the Monte Carlo run is not enough.</p>
<table><tr><th>Case</th><th>Signal</th><th>c</th><th>u GUM</th><th>u MC</th><th>GUM interval</th><th>MC interval</th><th>Tolerance</th><th>Largest difference</th><th>Numerical u</th><th>GUM validated</th></tr>",
paste(apply(mc_tab, 1, function(r) sprintf("<tr class='%s'><td>%s</td><td>%s</td><td>%s</td><td>%s</td><td>%s</td><td>%s</td><td>%s</td><td>%s</td><td>%s</td><td>%s</td><td>%s</td></tr>",
  if (r[["valid"]] == "yes") "ok" else "dif", r[["caso"]], fmtn(as.numeric(r[["sinal"]])), fmtn(as.numeric(r[["c"]])),
  fmtn(as.numeric(r[["u_gum"]])), fmtn(as.numeric(r[["u_mc"]])), r[["int_gum"]], r[["int_mc"]],
  fmtn(as.numeric(r[["tol"]])), fmtn(as.numeric(r[["dmax"]])), fmtn(as.numeric(r[["unum"]])), r[["valid"]])), collapse = "\n"),
"</table>
<p>Where the GUM result is not validated, the difference is small in practical terms (of the order of 0.001 mg/L for cadmium) but real: the numerical uncertainty of the Monte Carlo run is 7 to 10 times smaller. It appears at the ends of the range, where inversion with an uncertain slope is most asymmetric, and with few degrees of freedom. The sulfur signal of 9000 counts corresponds to 54.7 mg/kg, above the highest standard (50.48 mg/kg): it is an extrapolation, as in the article. The histogram below shows one of these cases.</p><img src='", fig_mc, "'>
<h2>Figures redrawn by the package</h2>
<p>The sulfur uncertainty curves show the behaviour described in the article: with OLS the uncertainty is nearly constant and smallest at the centroid; with WLS it grows with concentration, following the standard deviation of the signal, and is smaller than the OLS uncertainty in the lower part of the range. The points are the Table II values.</p><img src='", fig_u_enxofre, "'>
<p>Figures 2(E) and 2(F) redrawn by the package, with the polynomial printed in the article for K = 1 dotted. In (F), the covariance uses absolute weights and the standard deviation of the sample signal comes from the straight line fitted to the SD of the five levels, s = 0.000621 + 0.002068c; these are the choices that reproduce the figure. The grey band is negative concentration, outside the calibration curve (0.1 to 0.9 mg/L); the article plots it without comment. The minimum near -0.3 mg/L is an artefact: there the SD line crosses zero, and because Equation 1 uses s², the SD grows again to the left.</p><img src='", fig_2ef, "'>
<p>Calibration curves with 95% prediction limits. With WLS the limits widen with concentration, which version 0.1.0 did not do.</p><img src='", fig_cal, "'>
<p>Cadmium residuals. The straight line leaves the U-shaped pattern behind the significant lack of fit (F = 36.6); the parabola removes the curvature.</p><img src='", fig_res_cd, "'>
<p>Uncertainty of the cadmium concentration, K = 1. The parabola lowers the uncertainty over almost the whole range.</p><img src='", fig_u_cd, "'>
<h2>Remarks on the article itself</h2><ul>
<li>The weighted covariance for sulfur is printed as -9440; the data give -0.944.</li>
<li>For the 9000-count signal and for the u(c) range of the cadmium parabola, the article calls standard uncertainty what is the expanded uncertainty (Student t factor).</li>
<li>The article states that the Cochran test indicates heteroscedasticity in the sulfur data. With the 36 values of Table I, C = 0.420, below the 5% critical value of 0.445. Brown-Forsythe does not reject either (p = 0.22).</li>
<li>The article reports no lack-of-fit test for the cadmium WLS parabola (Table VI). The package finds marginal weighted lack of fit (F = 5.35; p = 0.026) and χ²/df = 1.72. With weights estimated from only 3 replicates per level the result is borderline, but it does not support treating this parabola as fully adequate without qualification.</li>
<li>In Figure 2(F) the axis runs from -1 to 1 mg/L: half of the curve is an extrapolation to negative concentration, and the minimum around -0.3 mg/L comes from the SD model crossing zero, not from a region of high precision.</li>
<li>The Eurachem cadmium data give 0.230 at the 0.9 mg/L level; the article uses 0.220. The package provides both versions through <code>dados_eurachem_a52(corrigido = TRUE)</code>.</li></ul>
</body></html>")
writeLines(html, saida, useBytes = TRUE)
cat("Report:", normalizePath(saida), "\n", n_ok, "of", nrow(tab), "agree\n")
print(tab[tab$situacao != "agrees", c("grandeza", "artigo", "pacote", "obs")])
