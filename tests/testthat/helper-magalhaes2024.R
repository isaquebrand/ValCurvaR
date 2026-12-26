# Sulfur data of de Magalhaes et al. (2024), Table I, as shipped with the
# package, renamed to the column names used by the validation tests.
enxofre_magalhaes <- local({
  d <- dados_enxofre_magalhaes2024()
  data.frame(concentracao = d$fracao_massica_mg_kg, replica = d$replica, contagens = d$contagens)
})

# The article's examples deliberately include a curve with significant lack of
# fit and signals outside the calibrated range; the warnings for those cases
# are tested in test-avisos-incerteza.R and silenced here.
retro <- function(...) suppressWarnings(retrocalcular_concentracao(...))
