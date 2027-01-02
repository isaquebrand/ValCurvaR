#' Validate analytical calibration data
#'
#' Keeps the original measurements in long format. A horizontal table is also
#' accepted: omit `sinal` and every numeric column other than `concentracao`
#' is converted internally to a replicate column. Replicates must not be
#' averaged before validation because they are needed for variance and
#' lack-of-fit diagnostics.
#'
#' @param dados A data frame.
#' @param concentracao Concentration column, supplied bare or as a string.
#'   Zero is accepted (blank); negative concentrations are refused.
#' @param sinal Instrumental response column, supplied bare or as a string.
#'   Omit it for horizontal data with one numeric response column per replicate.
#' @param replica Optional replicate identifier column.
#' @return A `data.frame` with standard internal columns `.x`, `.y` and
#'   `.replica`.
#' @export
validar_curva <- function(dados, concentracao, sinal = NULL, replica = NULL) {
  if (!is.data.frame(dados)) .valcurva_abort("`dados` must be a data frame.")
  x_name <- .valcurva_name(dados, substitute(concentracao))
  sinal_expr <- substitute(sinal)
  if (missing(sinal) || identical(sinal_expr, quote(NULL))) {
    return(.validar_tabela_horizontal(dados, x_name))
  }
  y_name <- .valcurva_name(dados, substitute(sinal))
  x <- dados[[x_name]]
  y <- dados[[y_name]]
  if (!is.numeric(x) || !is.numeric(y)) .valcurva_abort("Concentration and signal must be numeric.")
  if (anyNA(x) || anyNA(y) || any(!is.finite(x)) || any(!is.finite(y))) {
    .valcurva_abort("Concentration and signal must be finite, with no missing values.")
  }
  .valcurva_concentracao_valida(x)
  if (length(unique(x)) < 3L) .valcurva_abort("At least three concentration levels are required.")
  replica_expr <- substitute(replica)
  replica_name <- if (identical(replica_expr, quote(NULL))) NULL else .valcurva_name(dados, replica_expr)
  result <- data.frame(.x = x, .y = y, .replica = if (is.null(replica_name)) seq_along(x) else dados[[replica_name]])
  result <- result[order(result$.x, result$.replica), , drop = FALSE]
  attr(result, "valcurva_columns") <- c(concentracao = x_name, sinal = y_name, replica = replica_name)
  result
}

.valcurva_concentracao_valida <- function(x) {
  negativas <- sort(unique(x[x < 0]))
  if (length(negativas))
    .valcurva_abort(sprintf("Standard concentrations cannot be negative. Found: %s.", paste(format(negativas, trim = TRUE), collapse = ", ")))
  invisible(TRUE)
}

.validar_tabela_horizontal <- function(dados, x_name) {
  x <- dados[[x_name]]
  if (!is.numeric(x)) .valcurva_abort("Concentration must be numeric.")
  colunas_resposta <- setdiff(names(dados), x_name)
  colunas_resposta <- colunas_resposta[vapply(dados[colunas_resposta], is.numeric, logical(1))]
  if (!length(colunas_resposta)) .valcurva_abort("A wide table needs at least one numeric response column besides concentration.")
  longo <- do.call(rbind, lapply(colunas_resposta, function(nome) {
    data.frame(.x = x, .y = dados[[nome]], .replica = nome, stringsAsFactors = FALSE)
  }))
  if (anyNA(longo$.x) || anyNA(longo$.y) || any(!is.finite(longo$.x)) || any(!is.finite(longo$.y)))
    .valcurva_abort("Concentration and signals must be finite, with no missing values.")
  .valcurva_concentracao_valida(longo$.x)
  if (length(unique(longo$.x)) < 3L) .valcurva_abort("At least three concentration levels are required.")
  longo <- longo[order(longo$.x, longo$.replica), , drop = FALSE]
  attr(longo, "valcurva_columns") <- c(concentracao = x_name, sinal = paste(colunas_resposta, collapse = ", "), replica = "column name")
  longo
}
