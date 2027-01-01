test_that("location is equivariant under rescaling of the variables", {
  set.seed(1)
  x <- incompleteSample()
  D <- c(1, 10, 100)
  for (alpha in c(0, 0.5, 1)) {
    res <- powerShapeNA(x, alpha, eps = 1e-10)
    resScaled <- powerShapeNA(sweep(x, 2, D, "*"), alpha, eps = 1e-10)
    expect_equal(as.vector(resScaled$mu) / D, as.vector(res$mu), tolerance = 1e-6)
  }
})

test_that("alpha = 0 gives the Gaussian maximum likelihood estimate", {
  set.seed(1)
  x <- incompleteSample()
  res <- classicShapeNA(x, eps = 1e-10)
  em <- gaussianEM(x)
  expect_equal(as.vector(res$mu), em$mu, tolerance = 1e-6)
  expect_equal(shape2scatter(res), em$S, tolerance = 1e-6)
})
