# Latent Gaussian updates for non-Gaussian outcomes and treatments
# (Section 4.3 of Steiner and Steel, 2026; Steel and Zens, 2026).
# Names follow src/non_gaussian.jl of gIVBMA.jl.
#
# Column `j` of the latent matrix Q = [q_y : Q_x] is updated with an adaptive
# Barker proposal (Livingstone and Zanella, 2022). All functions are
# vectorised over observations; observations are updated independently since
# the conditional posterior factorises over rows.

#' Gradient of the log conditional posterior of latent column j
#'
#' @param obs Observed column j of `[y : X]` (with any 0/1 set values imputed).
#' @param Q Current latent matrix `[q_y : Q_x]`.
#' @param mean_y Mean of q_y implied by the outcome model, U rho.
#' @param mean_X Mean of Q_x implied by the treatment model, `V [Gamma; Delta]`.
#' @param v Output of `variances()`.
#' @noRd
gradient <- function(obs, Q, j, mean_y, mean_X, v, dist, r) {
  eps <- Q[, 1] - mean_y
  H <- Q[, -1, drop = FALSE] - mean_X
  resid <- eps - drop(H %*% v$a)
  q <- Q[, j]

  if (j == 1) {
    grad <- -resid / v$s_y_x
  } else {
    jj <- j - 1
    grad <- v$a[jj] / v$s_y_x * resid - drop(H %*% v$S_xx_inv[, jj])
  }

  if (dist == "PLN") {
    grad <- grad + obs - exp(q)
  } else if (dist == "BL") {
    mu <- inv_logit(q)
    grad <- grad + r * mu * (1 - mu) *
      (log(obs) - log1p(-obs) - digamma(mu * r) + digamma((1 - mu) * r))
  }
  grad
}

#' Log conditional posterior of latent column j, per observation
#'
#' Terms that do not depend on Q are dropped.
#' @noRd
posterior_q <- function(obs, Q, j, mean_y, mean_X, v, dist, r) {
  eps <- Q[, 1] - mean_y
  H <- Q[, -1, drop = FALSE] - mean_X
  resid <- eps - drop(H %*% v$a)
  post <- -resid^2 / (2 * v$s_y_x) -
    0.5 * rowSums((H %*% v$S_xx_inv) * H)

  q <- Q[, j]
  if (dist == "PLN") {
    post <- post + stats::dpois(obs, exp(q), log = TRUE)
  } else if (dist == "BL") {
    mu <- inv_logit(q)
    post <- post + stats::dbeta(obs, mu * r, (1 - mu) * r, log = TRUE)
  }
  post
}

#' Barker proposal
#' @noRd
barker_proposal <- function(q, grad, proposal_variance) {
  n <- length(q)
  z <- stats::rnorm(n, 0, sqrt(proposal_variance))
  b <- ifelse(stats::runif(n) < stats::plogis(grad * z), 1, -1)
  q + z * b
}

#' Log ratio of Barker proposal densities (reverse over forward)
#' @noRd
barker_correction_term <- function(curr, prop, grad_curr, grad_prop) {
  beta1 <- -grad_prop * (curr - prop)
  beta2 <- -grad_curr * (prop - curr)
  -(pmax(beta1, 0) + log1p(exp(-abs(beta1)))) +
    (pmax(beta2, 0) + log1p(exp(-abs(beta2))))
}

#' Log posterior of the Beta dispersion parameter r
#' @param r_prior Function returning the log prior density of r.
#' @noRd
post_r <- function(r, x, q, r_prior) {
  mu <- inv_logit(q)
  sum(stats::dbeta(x, mu * r, (1 - mu) * r, log = TRUE)) + r_prior(r)
}

#' Draw set values for Beta observations recorded as exactly 0 or 1
#'
#' Following Fernandez and Steel (1999), an observation of 0 (or 1) is treated
#' as an observation of the set (0, 0.0005) (or (0.9995, 1)) and a value is
#' drawn from the sampling distribution truncated to that set.
#' @param x Working copy of the observed column.
#' @param lower,upper Logical indices of the observations recorded as 0 / 1.
#' @noRd
set_values_0_1 <- function(x, q, r, lower, upper) {
  mu <- inv_logit(q)
  a <- mu * r
  b <- (1 - mu) * r
  if (any(lower)) x[lower] <- rtruncbeta(a[lower], b[lower], 1e-12, 0.0005)
  if (any(upper)) x[upper] <- rtruncbeta(a[upper], b[upper], 0.9995, 1 - 1e-12)
  x
}

#' Robbins-Monro style adaptation of a proposal scale
#' @noRd
adjust_variance <- function(curr_variance, acc_prob, desired_acc_prob, iter) {
  exp(log(curr_variance) + iter^(-0.6) * (acc_prob - desired_acc_prob))
}
