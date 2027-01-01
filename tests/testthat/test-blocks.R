expectGaussianMLE <- function(x) {
  res <- classicShapeNA(x, eps = 1e-10)
  em <- gaussianEM(x)
  expect_equal(as.vector(res$mu), em$mu, tolerance = 1e-5)
  expect_equal(shape2scatter(res), em$S, tolerance = 1e-5)
  res
}

test_that("an incomplete pattern can be the most frequent one", {
  set.seed(4)
  x <- matrix(rnorm(300), 100)
  x[1:60, 3] <- NA
  blocks <- expectGaussianMLE(x)$naBlocks
  # the complete observations still form the first block
  expect_equal(unname(blocks$D), c(3, 2))
  expect_equal(blocks$N, c(40, 100))
})

test_that("complete observations are not required", {
  set.seed(5)
  x <- matrix(rnorm(300), 100)
  x[1:33, 1] <- NA
  x[34:66, 2] <- NA
  x[67:100, 3] <- NA
  expectGaussianMLE(x)
  expect_silent(tylerShapeNA(x))
  expect_silent(tylerShapeNA(x, center = c(0, 0, 0)))
})

test_that("variables never observed together give an error", {
  set.seed(6)
  x <- matrix(rnorm(300), 100)
  x[1:50, 2] <- NA
  x[51:100, 3] <- NA
  expect_error(classicShapeNA(x), "never observed together")
})

test_that("data can be complete after removing observations with one value", {
  set.seed(7)
  x <- matrix(rnorm(300), 100)
  x[1:3, 2:3] <- NA
  expect_message(res <- classicShapeNA(x, eps = 1e-10), "Removed 3 observations")
  expect_equal(res$S, classicShape(x[-(1:3), ], eps = 1e-10)$S, tolerance = 1e-6)
  expect_s3_class(res$naBlocks, "naBlocks")

  pdf(NULL)
  on.exit(dev.off())
  expect_output(print(res$naBlocks))
  expect_no_error(plot(res$naBlocks))
  expect_no_error(barplot(res))
})

test_that("patterns are distinguished for many variables", {
  set.seed(8)
  x <- matrix(rnorm(300 * 60), 300)
  x[1:80, 60] <- NA
  x[81:160, 59] <- NA
  res <- classicShapeNA(x, center = numeric(60))
  expect_equal(res$naBlocks$N, c(140, 220, 300))
  out <- capture.output(printed <- print(res$naBlocks))
  expect_equal(unname(printed[, 61]), c(0, 1, 1))
})

test_that("each pattern forms one block, also for more than 100 patterns", {
  set.seed(9)
  x <- matrix(rnorm(20000), 2000)
  m <- matrix(runif(20000) < 0.3, 2000)
  m[1:300, ] <- FALSE
  x[m] <- NA
  x <- x[rowSums(!is.na(x)) > 1, ]
  res <- classicShapeNA(x, center = numeric(10))
  expect_length(res$naBlocks$N, nrow(unique(is.na(x))))
})

test_that("small patterns are accepted when the estimate is not degenerate", {
  set.seed(11)
  x <- matrix(rnorm(300 * 10), 300)
  x[matrix(runif(3000) < 0.4, 300)] <- NA
  x <- x[rowSums(!is.na(x)) >= 2, ]
  expect_no_warning(expectGaussianMLE(x))
  expect_no_warning(tylerShapeNA(x))
})

test_that("degenerate estimates give a warning", {
  set.seed(1)
  x <- matrix(rnorm(60 * 10), 60)
  x[matrix(runif(60 * 10) < 0.4, 60)] <- NA
  expect_warning(suppressMessages(classicShapeNA(x)), "nearly singular")
  expect_warning(suppressMessages(classicShapeNA(x, center = numeric(10))),
                 "nearly singular")
})

test_that("the check for degenerate estimates does not depend on the units", {
  expect_no_warning(warnIfDegenerate(diag(c(1, 1e12))))
  S <- matrix(c(1, 1 - 1e-9, 1 - 1e-9, 1), 2)
  expect_warning(warnIfDegenerate(S), "nearly singular")
})
