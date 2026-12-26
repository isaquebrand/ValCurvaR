#' Generate a complete calibration-validation report in PDF
#'
#' @param ajuste A `valcurva_fit` object.
#' @param arquivo Output PDF path. By default, a temporary file is used so the
#'   function does not write to the user's working directory.
#' @param titulo Title shown in the report.
#' @param criterios Optional acceptance criteria forwarded to [avaliar_adequacao()].
#' @param quiet Logical; suppress R Markdown progress messages.
#' @return Invisibly, the normalized path to the generated PDF.
#' @export
gerar_relatorio_pdf <- function(ajuste, arquivo = file.path(tempdir(), "relatorio-calibracao.pdf"),
                                titulo = "Calibration curve validation report",
                                criterios = list(), quiet = TRUE) {
  if (!inherits(ajuste, "valcurva_fit")) .valcurva_abort("`ajuste` must be a `valcurva_fit` object.")
  if (!requireNamespace("rmarkdown", quietly = TRUE) || !requireNamespace("knitr", quietly = TRUE))
    .valcurva_abort("Install the `rmarkdown` and `knitr` packages to generate the PDF.")
  template <- system.file("rmarkdown", "relatorio-calibracao.Rmd", package = "ValCurvaR")
  if (!nzchar(template)) .valcurva_abort("The R Markdown template was not found; reinstall the package.")
  arquivo <- normalizePath(arquivo, winslash = "/", mustWork = FALSE)
  diretorio <- dirname(arquivo)
  if (!dir.exists(diretorio)) dir.create(diretorio, recursive = TRUE, showWarnings = FALSE)
  resultado <- rmarkdown::render(template, output_file = basename(arquivo), output_dir = diretorio,
    params = list(ajuste = ajuste, titulo = titulo, criterios = criterios),
    envir = new.env(parent = globalenv()), quiet = quiet)
  invisible(normalizePath(resultado, winslash = "/", mustWork = TRUE))
}
