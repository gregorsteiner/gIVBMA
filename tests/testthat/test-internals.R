# Internal building blocks, checked against direct implementations of the
# formulas in gIVBMA.jl (which use explicit projection matrices).

proj <- function(A) A %*% solve(crossprod(A)) %*% t(A)

test_that("model_prior matches the Beta-binomial formula", {
  k <- 9
  m <- 3
  b <- (k - m) / m
  x <- c(TRUE, FALSE, TRUE, rep(FALSE, 6))
  direct <- log(beta(1 + 2, b + k - 2) / beta(1, b))
  expect_equal(model_prior(x, k, 1, m), direct)
  # probabilities over all model sizes sum to one
  total <- sum(vapply(0:k, function(j) {
    choose(k, j) * exp(model_prior(c(rep(TRUE, j), rep(FALSE, k - j)), k, 1, m))
  }, numeric(1)))
  expect_equal(total, 1)
  expect_equal(model_prior(logical(0), 0), 0)
})

test_that("QR-based outcome marginal likelihood matches the projection formula", {
  set.seed(1)
  n <- 30
  U <- cbind(1, matrix(rnorm(n * 3), n))
  y <- rnorm(n)
  s <- 0.7
  g <- 50
  julia <- -(ncol(U) / 2) * log(g + 1) -
    (1 / (2 * s)) * drop(t(y) %*% (diag(n) - g / (g + 1) * proj(U)) %*% y)
  expect_equal(marginal_likelihood_outcome(y, design_qr(U), s, g), julia)
})

test_that("QR-based treatment marginal likelihood matches the projection formula", {
  set.seed(2)
  n <- 40
  l <- 2
  V <- cbind(1, matrix(rnorm(n * 4), n))
  Xt <- matrix(rnorm(n * l), n)
  Sigma <- crossprod(matrix(rnorm(9), 3)) + diag(3)
  v <- variances(Sigma)
  B <- calc_B(v)
  g <- 80
  C <- solve(diag(l) + solve(B) / g)
  D <- B + diag(l) / g
  S <- -solve(v$S_xx) %*% D %*% C %*% t(Xt) %*% proj(V) %*% Xt %*% t(C)
  julia <- -(l * ncol(V) / 2) * log(g) - (ncol(V) / 2) * log(det(D)) -
    0.5 * sum(diag(S))
  expect_equal(marginal_likelihood_treatment(Xt, B, design_qr(V), v$S_xx_inv, g),
               julia)
})

test_that("variances() partitions Sigma correctly", {
  Sigma <- matrix(c(2, 0.5, 0.3, 0.5, 1, 0.2, 0.3, 0.2, 1.5), 3)
  v <- variances(Sigma)
  expect_equal(v$s_y_x, Sigma[1, 1] - Sigma[1, -1] %*% solve(Sigma[-1, -1]) %*% Sigma[-1, 1],
               ignore_attr = TRUE)
  expect_equal(v$a, drop(solve(Sigma[-1, -1], Sigma[-1, 1])))
})

test_that("inverse Wishart draws have the right mean and log density", {
  set.seed(3)
  S <- matrix(c(2, 0.3, 0.3, 1), 2)
  df <- 10
  draws <- replicate(4000, rinvwishart(df, S))
  expect_equal(apply(draws, c(1, 2), mean), S / (df - 2 - 1), tolerance = 0.05)

  # log density in one dimension equals the inverse gamma density
  x <- matrix(0.8)
  expect_equal(dinvwishart_log(x, 5, matrix(2)),
               dinvgamma_log(0.8, 5 / 2, 2 / 2))
})

test_that("matrix normal draws from a QR factor have the right covariance", {
  set.seed(4)
  A <- cbind(1, matrix(rnorm(60), 30))
  R <- qr.R(qr(A))
  V <- matrix(c(1, 0.4, 0.4, 2), 2)
  draws <- replicate(5000, rmatnorm_qr(matrix(0, 3, 2), R, V)[2, ])
  expect_equal(cov(t(draws)), solve(crossprod(A))[2, 2] * V, tolerance = 0.08)
})

test_that("truncated draws respect their bounds", {
  set.seed(5)
  x <- rtruncbeta(rep(0.5, 200), rep(2, 200), 1e-12, 0.0005)
  expect_true(all(x > 0 & x <= 0.0005))
  y <- replicate(200, rtruncnorm_lower(1, 2, 0.5))
  expect_true(all(y > 0.5))
})

test_that("Barker correction is zero for a zero gradient", {
  expect_equal(barker_correction_term(c(0, 1), c(1, 0), c(0, 0), c(0, 0)), c(0, 0))
})

test_that("Rao-Blackwell mixture quantiles match a direct computation", {
  set.seed(6)
  rb <- structure(list(mean = matrix(rnorm(500), ncol = 1, dimnames = list(NULL, "x")),
                       sd = matrix(runif(500, 0.5, 1), ncol = 1)),
                  class = "givbma_rbw")
  q <- quantile(rb, c(0.1, 0.9))
  cdf <- function(t) mean(pnorm(t, rb$mean, rb$sd))
  expect_equal(cdf(q[1, 1]), 0.1, tolerance = 1e-6)
  expect_equal(cdf(q[2, 1]), 0.9, tolerance = 1e-6)
  expect_equal(unname(mean(rb)), mean(rb$mean))
  d <- density(rb, n = 2000)
  expect_equal(sum(d$density) * diff(d$x[1:2]), 1, tolerance = 1e-3)
})

test_that("prior on the number of instruments sums to one and matches simulation", {
  p <- 2
  k <- 5
  m <- c(2.5, 3.5)
  pr <- prior_n_instruments(p, k, m)
  expect_length(pr, p + k + 1)
  expect_equal(sum(pr), 1)

  set.seed(7)
  sim <- replicate(40000, {
    wL <- rbeta(1, 1, (k - m[1]) / m[1])
    wM <- rbeta(1, 1, (k + p - m[2]) / m[2])
    rbinom(1, p, wM) + sum(rbinom(k, 1, wM) & !rbinom(k, 1, wL))
  })
  emp <- tabulate(sim + 1, nbins = p + k + 1) / length(sim)
  expect_equal(pr, emp, tolerance = 0.03)
})
