test_that("adequacy assessment does not approve unspecified criteria", {
  d <- validar_curva(curva_homocedastica, concentracao, sinal, replica)
  fit <- ajustar_curva(d, "ols")
  z <- avaliar_adequacao(fit)
  expect_match(z$conclusao, "No decision")
  expect_true(all(z$criterios$status == "not assessed"))
})

test_that("adequacy assessment applies explicit limits", {
  d <- validar_curva(curva_homocedastica, concentracao, sinal, replica)
  fit <- ajustar_curva(d, "ols")
  z <- avaliar_adequacao(fit, list(cv_max_percentual = 6, erro_relativo_retrocalculo_max_percentual = 6))
  expect_true(all(z$criterios$status[z$criterios$criterio %in% c("maximum CV per level (%)", "maximum mean relative error per level (%)")] == "meets"))
  audit <- relatorio_auditoria(fit, list(cv_max_percentual = 6))
  expect_true(is.matrix(audit$modelo$covariancia_coeficientes))
})
