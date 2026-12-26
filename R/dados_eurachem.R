#' Eurachem A5.2 calibration data
#'
#' Fifteen individual absorbance measurements at five cadmium calibration
#' levels. Values are transcribed from Table A5.2 of the Eurachem/CITAC
#' uncertainty guide and are supplied in long format to preserve replicates.
#'
#' The second replicate at 0.9 mg/L is 0.230 in the guide. de Magalhaes et al.
#' (2024, Braz. J. Anal. Chem. 11(43), 21-48, Table III) treat it as a typing
#' error and use 0.220: with 0.230 the standard deviation of that level is
#' more than three times the trend of the other four levels, and that single
#' digit decides whether the curve looks heteroscedastic.
#'
#' @references
#' Ellison, S. L. R.; Williams, A. (Eds). Eurachem/CITAC Guide CG 4:
#' Quantifying Uncertainty in Analytical Measurement, 3rd ed., 2012.
#' Example A5.
#'
#' de Magalhaes, W. F.; Kalid, R. A.; da Cunha, F. J. B.; Pellegrino, O.; de
#' Oliveira, E. C. The importance of teaching metrology for chemistry
#' undergraduate courses. Braz. J. Anal. Chem. 2024, 11 (43), 21-48.
#' doi:10.30744/brjac.2179-3425.RV-98-2023
#'
#' @source Table A5.2 of the Eurachem/CITAC guide; the corrected value follows
#'   Table III of de Magalhaes et al. (2024).
#' @param corrigido Logical. `FALSE` (default) returns the values as printed
#'   in the guide; `TRUE` replaces 0.230 by 0.220.
#' @return A data frame with `concentracao_mg_L`, `replica`, and `absorbancia`.
#'   The citation is attached as the `fonte` attribute.
#' @examples
#' dados <- dados_eurachem_a52()
#' curva <- validar_curva(dados, concentracao_mg_L, absorbancia, replica)
#' ajuste <- ajustar_curva(curva, metodo = "ols")
#' grafico_calibracao(ajuste)
#' @export
dados_eurachem_a52 <- function(corrigido = FALSE) {
  d <- utils::read.csv(
    system.file("extdata", "eurachem_a52.csv", package = "ValCurvaR"),
    check.names = FALSE
  )
  attr(d, "fonte") <- "Ellison, S. L. R.; Williams, A. (Eds). Eurachem/CITAC Guide CG 4, 3rd ed., 2012, Example A5, Table A5.2."
  if (isTRUE(corrigido)) {
    d$absorbancia[d$concentracao_mg_L == 0.9 & d$replica == 2] <- 0.220
    attr(d, "fonte") <- c(attr(d, "fonte"), paste("Value 0.220 (instead of 0.230) as in Table III of", "de Magalhaes, W. F.; Kalid, R. A.; da Cunha, F. J. B.; Pellegrino, O.; de Oliveira, E. C. The importance of teaching metrology for chemistry undergraduate courses. Braz. J. Anal. Chem. 2024, 11 (43), 21-48. doi:10.30744/brjac.2179-3425.RV-98-2023"))
  }
  d
}
