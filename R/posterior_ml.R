# Conditional posteriors and conditional marginal likelihoods (Section 4.2 of
# Steiner and Steel, 2026). The names follow src/posterior_ml.jl of gIVBMA.jl.
#
# Unlike the Julia code, projections are never formed explicitly: quadratic
# forms such as y' P_U y are computed from a QR decomposition of the design
# matrix, so the cost is O(n k^2) rather than O(n^2).

#' QR decomposition of a design matrix with full column rank
#'
#' @return The `qr` object with an added element `R` (upper triangular factor).
#' @noRd
design_qr <- function(A) {
  q <- qr(A)
  if (q$rank < ncol(A)) {
    stop("A design matrix does not have full column rank.", call. = FALSE)
  }
  q$R <- qr.R(q)
  q
}

#' Squared norm of the projection of the columns of Y onto span(A)
#'
#' Returns `Y' P_A Y` (a matrix) using the QR decomposition of A.
#' @noRd
proj_crossprod <- function(qrA, Y) {
  k <- ncol(qrA$qr)
  QtY <- qr.qty(qrA, as.matrix(Y))[seq_len(k), , drop = FALSE]
  crossprod(QtY)
}

#' Partition the structural covariance matrix
#'
#' @param Sigma (l+1) x (l+1) covariance matrix of (outcome, treatments).
#' @return A list with the conditional outcome variance `s_y_x`, the covariance
#'   vector `S_yx`, the treatment covariance `S_xx`, its inverse and
#'   `a = S_xx^-1 S_yx`.
#' @noRd
variances <- function(Sigma) {
  S_xx <- Sigma[-1, -1, drop = FALSE]
  S_yx <- Sigma[-1, 1]
  S_xx_inv <- chol2inv(chol(S_xx))
  a <- drop(S_xx_inv %*% S_yx)
  s_y_x <- Sigma[1, 1] - sum(S_yx * a)
  list(s_y_x = s_y_x, S_yx = S_yx, S_xx = S_xx, S_xx_inv = S_xx_inv, a = a)
}

#' B matrix of the treatment model, B = I + S_yx S_yx' S_xx^-1 / s_y_x
#' @noRd
calc_B <- function(v) {
  l <- length(v$S_yx)
  diag(l) + tcrossprod(v$S_yx) %*% v$S_xx_inv / v$s_y_x
}

# ---------------------------------------------------------------------------
# Outcome model
# ---------------------------------------------------------------------------

#' Log conditional marginal likelihood of the outcome model (up to a constant)
#'
#' Corresponds to the conditional Bayes factor below equation (5).
#' @param y_tilde Endogeneity-corrected outcome.
#' @param qrU QR of the outcome design `U = [1 : X : W_L]`.
#' @noRd
marginal_likelihood_outcome <- function(y_tilde, qrU, s_y_x, g) {
  kU <- ncol(qrU$qr)
  yPy <- proj_crossprod(qrU, y_tilde)[1, 1]
  -(kU / 2) * log(g + 1) -
    (1 / (2 * s_y_x)) * (sum(y_tilde^2) - g / (g + 1) * yPy)
}

#' Draw the outcome parameters from their conditional posterior, equation (5)
#'
#' @return A list with the draw `rho = (alpha, tau, beta)` and the conditional
#'   posterior means and variances of tau (used for Rao-Blackwellisation).
#' @noRd
post_sample_outcome <- function(y_tilde, qrU, s_y_x, g, l) {
  sf <- g / (g + 1)
  ls <- qr.coef(qrU, y_tilde)
  R <- qrU$R
  mean_rho <- sf * ls
  rho <- mean_rho + sqrt(s_y_x * sf) * backsolve(R, stats::rnorm(length(ls)))
  Rinv <- backsolve(R, diag(nrow(R)))
  var_diag <- s_y_x * sf * rowSums(Rinv^2)
  idx <- 1 + seq_len(l)
  list(rho = rho, tau_mean = mean_rho[idx], tau_var = var_diag[idx])
}

# ---------------------------------------------------------------------------
# Treatment model
# ---------------------------------------------------------------------------

#' Log conditional marginal likelihood of the treatment model, equation (7)
#'
#' Scalar g version.
#' @noRd
marginal_likelihood_treatment <- function(X_tilde, B, qrV, S_xx_inv, g) {
  kM <- ncol(qrV$qr)
  l <- ncol(X_tilde)
  I <- diag(l)
  C <- solve(I + solve(B) / g)
  D <- B + I / g
  XPX <- proj_crossprod(qrV, X_tilde)
  S <- -S_xx_inv %*% D %*% C %*% XPX %*% t(C)
  -(l * kM / 2) * log(g) - (kM / 2) * log(det(D)) - 0.5 * sum(diag(S))
}

#' Draw the treatment parameters from their conditional posterior, equation (6)
#'
#' Scalar g version. Returns the (1 + |M|) x l coefficient matrix
#' `[Gamma ; Delta_M]`.
#' @noRd
post_sample_treatment <- function(X_tilde, B, qrV, S_xx, g) {
  l <- ncol(X_tilde)
  I <- diag(l)
  ls <- qr.coef(qrV, X_tilde)
  C <- solve(I + solve(B) / g)
  col_cov <- symmetrise(solve(B + I / g) %*% S_xx)
  rmatnorm_qr(ls %*% t(C), qrV$R, col_cov)
}

#' Diagonal of the two-component G matrix
#'
#' The intercept and the candidate covariates get `sqrt(g[1])`, the fixed
#' instruments get `sqrt(g[2])` (Hahn et al., 2018).
#' @param ind Logical inclusion vector over (instruments, covariates).
#' @noRd
G_constr <- function(g, ind, p, k) {
  c(sqrt(g[1]), c(rep(sqrt(g[2]), p), rep(sqrt(g[1]), k))[ind])
}

#' Log conditional marginal likelihood, two-component g-prior (l = 1 only)
#' @param gd Diagonal of G (from `G_constr()`).
#' @noRd
marginal_likelihood_treatment_2c <- function(X_tilde, B, V, S_xx_inv, gd) {
  b <- B[1, 1]
  VtV <- crossprod(V)
  A_inv <- b * VtV + VtV / outer(gd, gd)
  RA <- chol(A_inv)
  A_G <- chol2inv(RA)
  logdet_A <- -2 * sum(log(diag(RA)))
  logdet_GVG <- 2 * sum(log(gd)) - logdet_pd(VtV)
  VX <- crossprod(V, X_tilde)
  0.5 * (logdet_A - logdet_GVG) +
    b^2 / 2 * sum(diag(S_xx_inv %*% crossprod(VX, A_G %*% VX)))
}

#' Draw the treatment parameters under the two-component g-prior (l = 1 only)
#' @noRd
post_sample_treatment_2c <- function(X_tilde, B, V, S_xx, gd) {
  b <- B[1, 1]
  VtV <- crossprod(V)
  A_inv <- symmetrise(b * VtV + VtV / outer(gd, gd))
  RA <- chol(A_inv)
  A_G <- chol2inv(RA)
  mean <- b * A_G %*% crossprod(V, X_tilde)
  rmatnorm_qr(mean, RA, S_xx)
}

# ---------------------------------------------------------------------------
# Covariance matrix
# ---------------------------------------------------------------------------

#' Draw Sigma under the inverse Wishart prior, equation (8)
#' @noRd
post_sample_cov_iw <- function(eps, H, nu) {
  E <- cbind(eps, H)
  rinvwishart(nu + nrow(E), diag(ncol(E)) + crossprod(E))
}

#' Draw Sigma under the Cholesky-based prior, equations (9) to (11) and (4)
#' @noRd
post_sample_cov_cholesky <- function(eps, H, nu, s_y_x, omega_a) {
  n <- nrow(H)
  l <- ncol(H)
  HtH <- crossprod(H)
  Lmat <- HtH + (s_y_x / omega_a) * diag(l)
  RL <- chol(Lmat)
  M <- chol2inv(RL)
  m <- drop(M %*% crossprod(H, eps))
  a_yx <- m + sqrt(s_y_x) * backsolve(RL, stats::rnorm(l))

  resid <- eps - drop(H %*% a_yx)
  s_new <- rinvgamma((n + nu) / 2, (sum(resid^2) + 1) / 2)
  S_xx <- rinvwishart(n + nu - 1, HtH + diag(l))

  A <- rbind(c(1, a_yx), cbind(0, diag(l)))
  D <- matrix(0, l + 1, l + 1)
  D[1, 1] <- s_new
  D[-1, -1] <- S_xx
  symmetrise(A %*% D %*% t(A))
}
