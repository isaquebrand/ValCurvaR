#' Evaluate calibration-curve adequacy against explicit criteria
#'
#' No universal acceptance limits are imposed. Supply only the limits applicable
#' to the analytical procedure, matrix, and intended range. A missing criterion
#' is reported as not assessed rather than silently approved.
#'
#' @param ajuste A `valcurva_fit` object.
#' @param criterios A named list. Supported names are `p_falta_ajuste_min`,
#'   `p_mandel_min`, `cv_max_percentual`, and
#'   `erro_relativo_retrocalculo_max_percentual`.
#' @details The relative back-calculation error is undefined at zero
#'   concentration; such levels are reported with `NA` relative error, keep
#'   their absolute error, and are left out of the relative-error criterion.
#' @return An object of class `valcurva_adequacao` with a criterion table,
#'   back-calculation table, and conclusion.
#' @export
avaliar_adequacao <- function(ajuste, criterios = list()) {
  if (!inherits(ajuste, "valcurva_fit")) .valcurva_abort("`ajuste` must be a `valcurva_fit` object.")
  permitidos <- c("p_falta_ajuste_min", "p_mandel_min", "cv_max_percentual", "erro_relativo_retrocalculo_max_percentual")
  desconhecidos <- setdiff(names(criterios), permitidos)
  if (length(desconhecidos)) .valcurva_abort(paste("Unknown criteria:", paste(desconhecidos, collapse = ", ")))
  if (length(criterios) && any(!vapply(criterios, function(x) is.numeric(x) && length(x) == 1L && is.finite(x), logical(1)))) .valcurva_abort("Each criterion must be a finite number.")
  d <- ajuste$dados
  x_back <- unname(.inverter(ajuste, d$.y))
  rel <- ifelse(d$.x != 0, 100 * (x_back - d$.x) / d$.x, NA_real_)
  back <- data.frame(concentracao = d$.x, sinal = d$.y, concentracao_retrocalculada = x_back,
                     erro_absoluto = x_back - d$.x, erro_relativo_percentual = rel)
  grupos <- split(back, back$concentracao)
  resumo_back <- data.frame(concentracao = as.numeric(names(grupos)),
    vies_absoluto = vapply(grupos, function(z) mean(z$erro_absoluto), numeric(1)),
    vies_percentual = vapply(grupos, function(z) mean(z$erro_relativo_percentual), numeric(1)),
    erro_absoluto_medio_percentual = vapply(grupos, function(z) mean(abs(z$erro_relativo_percentual)), numeric(1)),
    row.names = NULL)
  diag <- ajuste$diagnosticos; niveis <- diag$resumo_niveis
  make_row <- function(nome, valor, limite, sentido, disponivel = TRUE) {
    if (is.null(limite)) return(data.frame(criterio = nome, valor = valor, limite = NA_real_, status = "not assessed"))
    if (!disponivel || !is.finite(valor)) return(data.frame(criterio = nome, valor = NA_real_, limite = limite, status = "unavailable"))
    passou <- if (sentido == "min") valor >= limite else valor <= limite
    data.frame(criterio = nome, valor = valor, limite = limite, status = if (passou) "meets" else "does not meet")
  }
  tab <- rbind(
    make_row("lack-of-fit p-value", diag$falta_ajuste$p_valor, criterios$p_falta_ajuste_min, "min", diag$falta_ajuste$disponivel),
    make_row("Mandel test p-value", diag$mandel$p_valor, criterios$p_mandel_min, "min", diag$mandel$disponivel),
    make_row("maximum CV per level (%)", max(niveis$cv_percentual, na.rm = TRUE), criterios$cv_max_percentual, "max"),
    make_row("maximum mean relative error per level (%)", suppressWarnings(max(resumo_back$erro_absoluto_medio_percentual, na.rm = TRUE)), criterios$erro_relativo_retrocalculo_max_percentual, "max")
  )
  avaliados <- tab$status %in% c("meets", "does not meet")
  conclusao <- if (!any(avaliados)) "No decision: supply at least one applicable acceptance criterion." else if (any(tab$status == "does not meet")) "Does not meet the supplied criteria." else if (any(tab$status == "unavailable")) "Incomplete decision: at least one supplied criterion could not be assessed." else "Meets the supplied criteria; final approval requires technical review."
  structure(list(criterios = tab, retrocalculo_por_observacao = back, retrocalculo_por_nivel = resumo_back, conclusao = conclusao), class = "valcurva_adequacao")
}

#' Build an auditable calibration summary
#' @param ajuste A `valcurva_fit` object.
#' @param criterios Optional criteria forwarded to [avaliar_adequacao()].
#' @return A named list with model, diagnostics, adequacy assessment, and data.
#' @export
relatorio_auditoria <- function(ajuste, criterios = list()) {
  if (!inherits(ajuste, "valcurva_fit")) .valcurva_abort("`ajuste` must be a `valcurva_fit` object.")
  list(modelo = list(metodo = ajuste$metodo, grau = .grau(ajuste), pesos = ajuste$estrategia_pesos, covariancia = ajuste$covariancia, coeficientes = stats::coef(ajuste$modelo), covariancia_coeficientes = .covariancia(ajuste), graus_de_liberdade = stats::df.residual(ajuste$modelo)), dados_por_nivel = ajuste$diagnosticos$resumo_niveis, diagnosticos = ajuste$diagnosticos, adequacao = avaliar_adequacao(ajuste, criterios))
}
