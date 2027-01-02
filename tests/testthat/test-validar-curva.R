test_that("Negative standard concentrations are refused in long and wide tables", {
  longo <- data.frame(c = rep(c(-1, 0, 1, 2), each = 2), s = 1:8)
  largo <- data.frame(c = c(-1, 0, 1, 2), r1 = 1:4, r2 = 2:5)
  expect_error(validar_curva(longo, c, s), "cannot be negative. Found: -1")
  expect_error(validar_curva(largo, c), "cannot be negative. Found: -1")
})

test_that("Zero concentration and negative signals are accepted", {
  d <- data.frame(c = rep(0:3, each = 2), s = c(-0.01, 0.01, 1, 1.1, 2, 2.1, 3, 3.1))
  expect_equal(nrow(validar_curva(d, c, s)), 8L)
  expect_equal(nrow(validar_curva(data.frame(c = 0:3, r1 = c(-0.01, 1, 2, 3)), c)), 4L)
})
