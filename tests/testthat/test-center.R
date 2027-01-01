test_that("observations whose entries only sum to zero are kept", {
  set.seed(2)
  x <- rbind(matrix(rnorm(150), 50), c(1, -1, 0))
  expect_silent(res <- classicShape(x, center = c(0, 0, 0)))
  expect_equal(shape2scatter(res), crossprod(x) / 51, tolerance = 1e-6)
  expect_silent(tylerShape(x))

  x[1:10, 3] <- NA
  x <- rbind(x, c(1, -1, NA))
  expect_silent(classicShapeNA(x, center = c(0, 0, 0)))
  expect_silent(tylerShapeNA(x))
})

test_that("observations equal to the given center are removed", {
  set.seed(2)
  x <- matrix(rnorm(150), 50)
  expect_message(res <- tylerShape(rbind(x, 0), center = c(0, 0, 0)), "Found 1 observation")
  expect_equal(res$S, tylerShape(x, center = c(0, 0, 0))$S)
})

test_that("an incomplete observation at the current center keeps the blocks intact", {
  set.seed(3)
  x <- matrix(rnorm(300), 100)
  x[1:20, 3] <- NA
  x[21:30, 2] <- NA
  x[1, 1:2] <- 0
  for (alpha in c(0.5, 1)) {
    res <- suppressMessages(powerShapeNA(x, alpha, eps = 1e-9))
    shifted <- powerShapeNA(x + 5, alpha, eps = 1e-9)
    expect_equal(as.vector(shifted$mu) - 5, as.vector(res$mu), tolerance = 1e-5)
    expect_equal(shifted$S, res$S, tolerance = 1e-5)
  }
})

test_that("observations without values are not reported as equal to the center", {
  set.seed(13)
  x <- matrix(rnorm(300), 100)
  x[1:20, 3] <- NA
  expect_message(res <- tylerShapeNA(rbind(x, NA), center = c(0, 0, 0)),
                 "Removed 1 observation with less than 2 responses")
  expect_no_message(tylerShapeNA(rbind(x, NA), center = c(0, 0, 0)),
                    message = "coinciding")
  expect_equal(res$S, tylerShapeNA(x, center = c(0, 0, 0))$S)
})
