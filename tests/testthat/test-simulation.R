# Invalid instruments (Section 6.1 of Steiner and Steel, 2026): with enough
# data, valid instruments should get a high probability of being an
# instrument and invalid ones a low probability.

test_that("instrument probabilities separate valid from invalid instruments", {
  skip_on_cran()
  set.seed(2026)
  n <- 500
  p <- 10
  s <- 3
  Z <- matrix(rnorm(n * p), n, p, dimnames = list(NULL, paste0("z", 1:p)))
  Sigma <- matrix(c(1, 0.5, 0.5, 1), 2)
  E <- matrix(rnorm(2 * n), n) %*% chol(Sigma)
  x <- drop(Z %*% rep(0.25, p)) + E[, 2]
  y <- 0.1 * x + drop(Z[, 1:s] %*% rep(1, s)) + E[, 1]

  fit <- givbma(y, x, Z, iter = 3000, burn = 1000, g_prior = "hyper-g/n",
                progress = FALSE)
  ip <- instrument_prob(fit)
  expect_true(all(ip[1:s] < 0.2))
  expect_true(all(ip[(s + 1):p] > 0.8))
  expect_lt(abs(coef(fit) - 0.1), 0.15)
  expect_equal(unname(n_instruments(fit)$p_unidentified["posterior"]), 0)
})
