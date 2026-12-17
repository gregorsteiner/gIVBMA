test_that("formula and matrix interfaces give identical draws", {
  d <- cg_matrices()
  set.seed(42)
  f1 <- givbma(cg_formula, data = carstensen_gundlach, iter = 200, burn = 50,
               progress = FALSE)
  set.seed(42)
  f2 <- givbma(d$y, d$X, d$Z, iter = 200, burn = 50, progress = FALSE)
  expect_equal(f1$draws, f2$draws)
  expect_equal(coef(f1), coef(f2))
  expect_s3_class(f1, "givbma")
  expect_identical(f1$names$outcome, "lngdpc")
})

test_that("three-part formulas set fixed instruments", {
  set.seed(1)
  fit <- givbma(lngdpc ~ rule | frost + humid + coast | maleco + lnmort,
                data = carstensen_gundlach, iter = 200, burn = 50,
                progress = FALSE)
  expect_equal(fit$names$instruments, c("maleco", "lnmort"))
  expect_equal(fit$names$candidates, c("frost", "humid", "coast"))
  expect_equal(ncol(fit$draws$L), 3)
  expect_equal(ncol(fit$draws$M), 5)
  tab <- pip(fit, sort = "none")
  expect_true(all(is.na(tab$PIP_L[tab$type == "fixed instrument"])))
  expect_equal(tab$P_instrument[1:2], tab$PIP_M[1:2])
})

test_that("only fixed instruments (no candidates) is supported", {
  set.seed(1)
  fit <- givbma(lngdpc ~ rule | 1 | maleco + lnmort + humid,
                data = carstensen_gundlach, iter = 200, burn = 50,
                progress = FALSE)
  expect_equal(fit$settings$k, 0)
  expect_equal(ncol(fit$draws$L), 0)
  expect_true(all(is.finite(coef(fit))))
  expect_s3_class(summary(fit), "summary.givbma")
})

test_that("thinning and draw counts are respected", {
  fit <- quick_fit(thin = 4)
  expect_equal(length(fit$draws$alpha), 50)
  expect_equal(dim(fit$draws$Sigma), c(3, 3, 50))
  expect_equal(nobs(fit), 44)
})

test_that("Beta-logistic data are not modified by the 0/1 set values", {
  d <- cg_matrices()
  X0 <- d$X
  set.seed(1)
  fit <- givbma(d$y, d$X, d$Z, dist = c("gaussian", "gaussian", "BL"),
                iter = 200, burn = 50, progress = FALSE)
  expect_identical(d$X, X0)
  expect_identical(fit$data$X, X0)
  expect_true(any(fit$data$X[, "malfal"] %in% c(0, 1)))
})

test_that("Poisson-log-normal outcomes run", {
  set.seed(9)
  n <- 80
  z <- matrix(rnorm(n * 3), n, dimnames = list(NULL, paste0("z", 1:3)))
  u <- rnorm(n)
  x <- z[, 1] + u + rnorm(n)
  y <- rpois(n, exp(0.5 + 0.3 * x + 0.5 * u))
  fit <- givbma(y, x, z, dist = c("PLN", "gaussian"), iter = 300, burn = 100,
                progress = FALSE)
  expect_true(is.finite(coef(fit)))
})

test_that("dist is normalised and validated", {
  expect_equal(normalise_dist(c("Gaussian", "poisson", "beta"), 2),
               c("gaussian", "PLN", "BL"))
  expect_equal(normalise_dist("gaussian", 2), rep("gaussian", 3))
  expect_error(normalise_dist(c("gaussian", "t"), 1), "Unknown distribution")
  expect_error(normalise_dist(c("gaussian", "gaussian"), 2), "length 3")
})

test_that("invalid inputs give informative errors", {
  d <- cg_matrices()
  expect_error(givbma(d$y, d$X, d$Z, burn = 3000), "smaller than `iter`")
  expect_error(givbma(d$y, d$X, d$Z, dist = c("gaussian", "BL", "gaussian")),
               "outside \\[0, 1\\]")
  expect_error(givbma(d$y, d$X, d$Z, dist = c("PLN", "gaussian", "gaussian")),
               "count")
  expect_error(givbma(d$y, d$X, d$Z, two_comp = TRUE), "single")
  expect_error(givbma(d$y, d$X[, 1], d$Z, two_comp = TRUE), "fixed instruments")
  expect_error(givbma(d$y, d$X, d$Z, m = c(0, 2)), "strictly between")
  expect_error(givbma(d$y, d$X, d$Z, nu = 1), "greater than 2")
  expect_error(givbma(d$y, d$X, cbind(d$Z, d$Z[, 1, drop = FALSE] * 2,
                                     deparse.level = 0)), "unique|full column rank")
  expect_error(givbma(d$y[-1], d$X, d$Z), "same number of rows")
  expect_error(givbma(lngdpc ~ rule, data = carstensen_gundlach), "form")
})
