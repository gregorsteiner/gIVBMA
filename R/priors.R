# Prior densities used by the sampler (all on the log scale).

#' Beta-binomial prior on the model space (log scale)
#'
#' Prior probability of a model with inclusion vector `x` out of `k` potential
#' variables, when each variable is included independently with probability
#' `w` and `w ~ Beta(a, b)` (Section 3.3 of Steiner and Steel, 2026). Following
#' Ley and Steel (2009), `b = (k - m) / m` where `m` is the prior mean model
#' size.
#'
#' @param x Logical inclusion vector.
#' @param k Number of potential variables.
#' @param a First Beta hyperparameter (1 gives the Ley and Steel prior).
#' @param m Prior mean model size, `0 < m < k`.
#' @return Log prior probability.
#' @noRd
model_prior <- function(x, k, a = 1, m = k / 2) {
  if (k == 0) return(0)
  b <- (k - m) / m
  kj <- sum(x)
  lgamma(a + b) - (lgamma(a) + lgamma(b)) + lgamma(a + kj) +
    lgamma(b + k - kj) - lgamma(a + b + k)
}

#' Hyper-g/n prior (log density)
#'
#' `p(g) = (a - 2) / (2 n) * (1 + g / n)^(-a / 2)` (Liang et al., 2008).
#'
#' @param g Value of g (> 0).
#' @param a Hyperparameter, `a > 2`.
#' @param n Sample size.
#' @return Log density.
#' @noRd
log_hyper_g_n <- function(g, a = 3, n = 100) {
  log((a - 2) / (2 * n)) - (a / 2) * log1p(g / n)
}

#' Log prior on the inverse Wishart degrees of freedom
#'
#' Exponential with scale 1, shifted by `l + 1` (Section 3.2).
#'
#' @noRd
log_prior_nu <- function(nu, l) {
  stats::dexp(nu - (l + 1), rate = 1, log = TRUE)
}
