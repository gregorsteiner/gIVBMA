# Port of test/runtests.jl of gIVBMA.jl: the five specifications fitted to
# the Carstensen and Gundlach (2006) data, checking the Rao-Blackwellised
# posterior means of the treatment effects against the expected values.
# (The log predictive score check of the Julia tests is not ported.)

expected_taus <- c(rule = 0.8, malfal = -1.0)

check_fit <- function(fit) {
  expect_s3_class(fit, "givbma")
  expect_s3_class(rbw(fit), "givbma_rbw")
  expect_s3_class(summary(fit), "summary.givbma")
  tab <- pip(fit)
  probs <- as.matrix(tab[, c("PIP_M", "P_instrument", "P_both",
                             "P_outcome_only", "P_excluded")])
  expect_true(all(probs >= 0 & probs <= 1))
  expect_equal(rowSums(tab[, c("P_instrument", "P_both", "P_outcome_only",
                               "P_excluded")]), rep(1, nrow(tab)))
  ni <- n_instruments(fit)
  expect_equal(sum(ni$table$posterior), 1)
  for (tp in c("effect", "instruments", "pip", "n_instruments", "endogeneity",
               "trace", "model_size")) {
    expect_s3_class(plot(fit, type = tp), "ggplot")
  }
}

test_that("default specification (BRIC, IW)", {
  skip_on_cran()
  d <- cg_matrices()
  set.seed(1)
  res <- givbma(d$y, d$X, d$Z, progress = FALSE)
  expect_true(all(abs(coef(res) - expected_taus) < 0.2))
  check_fit(res)
})

test_that("hyper-g/n prior", {
  skip_on_cran()
  d <- cg_matrices()
  set.seed(2)
  res <- givbma(d$y, d$X, d$Z, g_prior = "hyper-g/n", progress = FALSE)
  expect_true(all(abs(coef(res) - expected_taus) < 0.2))
  check_fit(res)
})

test_that("Beta-logistic malfal", {
  skip_on_cran()
  d <- cg_matrices()
  set.seed(3)
  res <- givbma(d$y, d$X, d$Z, dist = c("gaussian", "gaussian", "BL"),
                progress = FALSE)
  expect_true(all(abs(coef(res) - expected_taus) < 0.2))
  check_fit(res)
})

test_that("two-component g-prior with fixed instruments", {
  skip_on_cran()
  d <- cg_matrices()
  set.seed(4)
  # Julia: givbma(y, X[:, 1], Z[:, 1:2], Z[:, 3:8]; two_comp = true, g_prior = "hyper-g/n")
  res <- givbma(d$y, d$X[, "rule", drop = FALSE], d$Z[, 1:2], d$Z[, 3:8],
                two_comp = TRUE, g_prior = "hyper-g/n", progress = FALSE)
  expect_lt(abs(coef(res)[["rule"]] - 1.0), 0.3)
  expect_equal(ncol(res$draws$g), 3)
  check_fit(res)
})

test_that("Cholesky covariance prior with Beta-logistic malfal and hyper-g/n", {
  skip_on_cran()
  d <- cg_matrices()
  set.seed(5)
  res <- givbma(d$y, d$X, d$Z, dist = c("gaussian", "gaussian", "BL"),
                g_prior = "hyper-g/n", cov_prior = "Cholesky", progress = FALSE)
  expect_true(all(abs(coef(res) - expected_taus) < 0.2))
  check_fit(res)
})
