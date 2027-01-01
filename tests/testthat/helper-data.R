# Heavy-tailed sample with values missing at random in all but the first variable
incompleteSample <- function(n = 500, prob = 0.15) {
  S <- toeplitz(c(1, 0.5, 0.25))
  x <- (matrix(rnorm(3 * n), n) %*% chol(S)) / sqrt(rchisq(n, 3) / 3)
  m <- matrix(runif(3 * n) < prob, n)
  m[, 1] <- FALSE
  x[m] <- NA
  x[rowSums(!is.na(x)) >= 2, ]
}

# Gaussian maximum likelihood estimate for incomplete data via the EM algorithm
gaussianEM <- function(x, iterations = 500) {
  p <- ncol(x)
  mu <- colMeans(x, na.rm = TRUE)
  S <- diag(p)
  for (k in seq_len(iterations)) {
    filled <- x
    C <- matrix(0, p, p)
    for (i in seq_len(nrow(x))) {
      o <- !is.na(x[i, ])
      if (all(o)) next
      B <- S[!o, o, drop = FALSE] %*% solve(S[o, o])
      filled[i, !o] <- mu[!o] + B %*% (x[i, o] - mu[o])
      C[!o, !o] <- C[!o, !o] + S[!o, !o] - B %*% S[o, !o]
    }
    mu <- colMeans(filled)
    S <- (crossprod(sweep(filled, 2, mu)) + C) / nrow(x)
  }
  list(mu = mu, S = S)
}
