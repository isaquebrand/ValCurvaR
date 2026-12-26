test_that("Eurachem A5.2 data retain all individual replicates", {
  d <- dados_eurachem_a52()
  expect_equal(nrow(d), 15)
  expect_equal(length(unique(d$concentracao_mg_L)), 5)
  expect_equal(d$absorbancia[d$concentracao_mg_L == 0.9], c(0.215, 0.230, 0.216))
})

test_that("Sulfur data match Table I of de Magalhaes et al. (2024)", {
  d <- dados_enxofre_magalhaes2024()
  expect_identical(names(d), c("fracao_massica_mg_kg", "replica", "contagens"))
  expect_equal(nrow(d), 36L)
  expect_equal(unique(d$fracao_massica_mg_kg), c(0, 5.04, 10.29, 15.16, 25.18, 50.48))
  expect_equal(as.numeric(tapply(d$contagens, d$fracao_massica_mg_kg, sum)), c(1076, 5831, 11176, 15791, 25046, 50037))
  expect_match(attr(d, "fonte")[1], "10.30744/brjac.2179-3425.RV-98-2023", fixed = TRUE)
})

test_that("Corrected cadmium data cite the article", {
  expect_length(attr(dados_eurachem_a52(), "fonte"), 1L)
  expect_match(attr(dados_eurachem_a52(corrigido = TRUE), "fonte")[2], "Magalhaes", fixed = TRUE)
})
