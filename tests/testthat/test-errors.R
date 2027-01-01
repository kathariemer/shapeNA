test_that("errors during the estimation stop the function", {
  set.seed(10)
  x <- matrix(rnorm(200), 100)
  x <- cbind(x, x[, 1])
  expect_error(classicShape(x), "singular")
  expect_error(tylerShape(x, center = c(0, 0, 0)), "singular")
  x[1:20, 2] <- NA
  expect_error(classicShapeNA(x), "singular")
  expect_error(tylerShapeNA(x, center = c(0, 0, 0)), "singular")
})

test_that("the first iteration is reported as iteration 1", {
  expect_error(stopInBlock(simpleError("reason"), 0, 2),
               "iteration 1, block 2: reason")
})

test_that("a variable without observed values gives an error", {
  set.seed(12)
  x <- matrix(rnorm(300), 100)
  x[, 3] <- NA
  expect_error(classicShapeNA(x), "no observed values")
})
