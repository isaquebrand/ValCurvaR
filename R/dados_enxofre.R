#' Sulfur in mineral oil calibration data
#'
#' Thirty-six instrumental responses (counts) at six sulfur mass fractions,
#' from 0 to 50.48 mg/kg, with six replicates each, measured by monochromatic
#' wavelength-dispersive X-ray fluorescence (ASTM D7039) on certified
#' reference materials in mineral oil. Supplied in long format to preserve
#' replicates.
#'
#' The values are Table I of de Magalhaes et al. (2024), which reproduces, with
#' permission of Quimica Nova, the data of de Farias et al. (2015). The 2024
#' article uses them to compare OLS and WLS fits; its Table II gives the
#' coefficients and prediction uncertainties reproduced by the package tests.
#'
#' @references
#' de Farias, S. L.; da Costa, L. G.; Calili, R. F.; Rios, R. M.; de Oliveira,
#' E. C. Metrological evaluation of the analytical curve for the determination
#' of sulfur at very low concentrations in S-10 diesel oil (title translated from Portuguese).
#' Quim. Nova 2015, 38 (6), 852-858. doi:10.5935/0100-4042.20150071
#'
#' de Magalhaes, W. F.; Kalid, R. A.; da Cunha, F. J. B.; Pellegrino, O.; de
#' Oliveira, E. C. The importance of teaching metrology for chemistry
#' undergraduate courses. Braz. J. Anal. Chem. 2024, 11 (43), 21-48.
#' doi:10.30744/brjac.2179-3425.RV-98-2023
#'
#' @source Table I of de Magalhaes et al. (2024), from de Farias et al. (2015).
#' @return A data frame with `fracao_massica_mg_kg`, `replica`, and `contagens`.
#'   The citation is attached as the `fonte` attribute.
#' @examples
#' dados <- dados_enxofre_magalhaes2024()
#' curva <- validar_curva(dados, fracao_massica_mg_kg, contagens, replica)
#' ols <- ajustar_curva(curva, metodo = "ols")
#' wls <- ajustar_curva(curva, metodo = "wls", covariancia = "pesos_absolutos")
#' retrocalcular_concentracao(wls, c(1860.67, 4174.33), modelo_sinal = "dp_linear")
#' @export
dados_enxofre_magalhaes2024 <- function() {
  d <- utils::read.csv(
    system.file("extdata", "enxofre_magalhaes2024.csv", package = "ValCurvaR"),
    check.names = FALSE
  )
  attr(d, "fonte") <- c(
    "de Magalhaes, W. F.; Kalid, R. A.; da Cunha, F. J. B.; Pellegrino, O.; de Oliveira, E. C. The importance of teaching metrology for chemistry undergraduate courses. Braz. J. Anal. Chem. 2024, 11 (43), 21-48. doi:10.30744/brjac.2179-3425.RV-98-2023",
    "de Farias, S. L.; da Costa, L. G.; Calili, R. F.; Rios, R. M.; de Oliveira, E. C. Quim. Nova 2015, 38 (6), 852-858. doi:10.5935/0100-4042.20150071")
  d
}
