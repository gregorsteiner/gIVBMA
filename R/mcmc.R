# The gIVBMA Gibbs sampler (Algorithm 1 of Steiner and Steel, 2026).
# This follows src/mcmc.jl of gIVBMA.jl step by step.

#' Propose a new model by flipping one inclusion indicator (MC3)
#' @noRd
mc3_proposal <- function(curr) {
  ind <- sample.int(length(curr), 1)
  curr[ind] <- !curr[ind]
  curr
}

#' Accept with log acceptance ratio `log_acc` (NaN counts as rejection)
#' @noRd
mh_accept <- function(log_acc) {
  if (is.na(log_acc)) return(FALSE)
  log(stats::runif(1)) < log_acc
}

#' Acceptance probability min(1, exp(log_acc)), with NaN mapped to 0
#' @noRd
acc_prob <- function(log_acc) {
  out <- exp(pmin(0, log_acc))
  out[is.na(out)] <- 0
  out
}

#' Run the gIVBMA sampler
#'
#' @param y Outcome vector (length n).
#' @param X n x l matrix of endogenous variables.
#' @param Z n x p matrix of fixed instruments (may have zero columns); these
#'   can only enter the treatment model.
#' @param W n x k matrix of candidates that may enter both models.
#' @param dist Character vector of length l + 1 with elements "gaussian",
#'   "PLN" or "BL".
#' @param m Length-2 vector of prior mean model sizes (outcome, treatment).
#' @param nu Fixed degrees of freedom, or NULL for the hyperprior.
#' @param r_prior Function returning the log prior density of the Beta
#'   dispersion parameter.
#' @return A list of posterior draws and sampler diagnostics.
#' @noRd
givbma_mcmc <- function(y, X, Z, W, iter, burn, thin, dist, two_comp, g_prior,
                        hyper_g_a, m, cov_prior, nu, omega_a, r_prior,
                        keep_latent, progress) {
  n <- nrow(X)
  l <- ncol(X)
  p <- ncol(Z)
  k <- ncol(W)
  iota <- rep(1, n)

  # Centre instruments and covariates
  Z_c <- centre_cols(Z)
  W_c <- centre_cols(W)
  ZW_c <- cbind(Z_c, W_c)

  random_g <- identical(g_prior, "hyper-g/n")
  random_nu <- is.null(nu)
  c_2c <- 1 / 2

  # Latent Gaussian representation. Gaussian columns are the data themselves.
  Yobs <- cbind(y, X)
  Q <- Yobs
  non_gauss <- which(dist != "gaussian")
  set0 <- set1 <- vector("list", l + 1)
  for (j in non_gauss) {
    if (dist[j] == "PLN") {
      Q[, j] <- log(Yobs[, j] + 0.5)
    } else if (dist[j] == "BL") {
      set0[[j]] <- Yobs[, j] <= 0.0005
      set1[[j]] <- Yobs[, j] >= 0.9995
      Q[, j] <- stats::qlogis(pmin(pmax(Yobs[, j], 0.001), 0.999))
    }
  }
  pv_Q <- matrix(0.1, n, l + 1)
  r <- rep(1, l + 1)
  pv_r <- rep(0.1, l + 1)

  # Starting values
  L <- sample(c(TRUE, FALSE), k, replace = TRUE)
  M <- sample(c(TRUE, FALSE), k + p, replace = TRUE)
  rho <- rep(0, 1 + l + sum(L))
  Lambda <- matrix(0, 1 + sum(M), l)
  Sigma <- diag(l + 1)

  g_L <- max(n, (k + l + 1)^2)
  g_M <- max(n, (k + p + 1)^2)
  pv_gL <- pv_gM <- 0.01

  if (random_nu) {
    nu <- l + 2
    pv_nu <- 0.01
  }

  U <- cbind(iota, X, W_c[, L, drop = FALSE])
  qrU <- design_qr(U)
  V <- cbind(iota, ZW_c[, M, drop = FALSE])
  qrV <- design_qr(V)

  # Log target for nu given Sigma (the hyperprior times the prior on Sigma)
  log_target_nu <- function(nu_val, Sigma) {
    if (nu_val <= l + 1) return(-Inf)
    if (cov_prior == "IW") {
      dinvwishart_log(Sigma, nu_val, diag(l + 1)) + log_prior_nu(nu_val, l)
    } else {
      vv <- variances(Sigma)
      dinvgamma_log(vv$s_y_x, nu_val / 2, 1 / 2) +
        dinvwishart_log(vv$S_xx, nu_val - 1, diag(l)) +
        log_prior_nu(nu_val, l)
    }
  }

  # Storage
  nsave <- floor((iter - burn) / thin)
  out_alpha <- numeric(nsave)
  out_tau <- matrix(0, nsave, l)
  out_beta <- matrix(0, nsave, k)
  out_Gamma <- matrix(0, nsave, l)
  out_Delta <- array(0, c(nsave, k + p, l))
  out_Sigma <- array(0, c(l + 1, l + 1, nsave))
  out_L <- matrix(FALSE, nsave, k)
  out_M <- matrix(FALSE, nsave, k + p)
  out_g <- matrix(0, nsave, if (two_comp) 3 else 2)
  out_nu <- numeric(nsave)
  out_r <- matrix(1, nsave, l + 1)
  out_rb_mean <- matrix(0, nsave, l)
  out_rb_var <- matrix(0, nsave, l)
  out_Q <- if (keep_latent && length(non_gauss)) {
    array(0, c(n, length(non_gauss), nsave))
  } else {
    NULL
  }

  acc <- list(L = 0, M = 0, g_L = 0, g_M = 0, nu = 0,
              r = rep(0, l + 1), Q = rep(0, l + 1))

  pb <- NULL
  if (isTRUE(progress)) {
    pb <- utils::txtProgressBar(min = 0, max = iter, style = 3)
    on.exit(close(pb), add = TRUE)
  }
  pb_step <- max(1, iter %/% 100)

  s <- 0
  for (i in seq_len(iter)) {
    v <- variances(Sigma)
    B <- calc_B(v)

    # (a) Latent Gaussian update --------------------------------------------
    if (length(non_gauss)) {
      mean_y <- drop(U %*% rho)
      mean_X <- V %*% Lambda
      for (j in non_gauss) {
        d <- dist[j]
        if (d == "BL" && (any(set0[[j]]) || any(set1[[j]]))) {
          Yobs[, j] <- set_values_0_1(Yobs[, j], Q[, j], r[j],
                                      set0[[j]], set1[[j]])
        }
        obs <- Yobs[, j]
        q_curr <- Q[, j]
        grad_curr <- gradient(obs, Q, j, mean_y, mean_X, v, d, r[j])
        post_curr <- posterior_q(obs, Q, j, mean_y, mean_X, v, d, r[j])

        q_prop <- barker_proposal(q_curr, grad_curr, pv_Q[, j])
        Q_prop <- Q
        Q_prop[, j] <- q_prop
        grad_prop <- gradient(obs, Q_prop, j, mean_y, mean_X, v, d, r[j])
        post_prop <- posterior_q(obs, Q_prop, j, mean_y, mean_X, v, d, r[j])
        corr <- barker_correction_term(q_curr, q_prop, grad_curr, grad_prop)

        a_prob <- acc_prob(post_prop - post_curr + corr)
        accepted <- stats::runif(n) < a_prob
        Q[accepted, j] <- q_prop[accepted]
        pv_Q[, j] <- adjust_variance(pv_Q[, j], a_prob, 0.57, i)
        acc$Q[j] <- acc$Q[j] + mean(a_prob)

        if (d == "BL") {
          r_prop <- stats::rlnorm(1, log(r[j]), pv_r[j])
          log_acc <- post_r(r_prop, obs, Q[, j], r_prior) + log(r_prop) -
            (post_r(r[j], obs, Q[, j], r_prior) + log(r[j]))
          a_r <- acc_prob(log_acc)
          if (stats::runif(1) < a_r) r[j] <- r_prop
          pv_r[j] <- adjust_variance(pv_r[j], a_r, 0.234, i)
          acc$r[j] <- acc$r[j] + a_r
        }
      }
    }

    q_y <- Q[, 1]
    Q_x <- Q[, -1, drop = FALSE]
    H <- Q_x - V %*% Lambda
    y_tilde <- q_y - drop(H %*% v$a)

    # (b) Outcome model update ----------------------------------------------
    ml_out <- marginal_likelihood_outcome(y_tilde, qrU, v$s_y_x, g_L)
    if (k > 0) {
      L_prop <- mc3_proposal(L)
      U_prop <- cbind(iota, X, W_c[, L_prop, drop = FALSE])
      qrU_prop <- design_qr(U_prop)
      ml_prop <- marginal_likelihood_outcome(y_tilde, qrU_prop, v$s_y_x, g_L)
      log_acc <- ml_prop + model_prior(L_prop, k, 1, m[1]) -
        (ml_out + model_prior(L, k, 1, m[1]))
      if (mh_accept(log_acc)) {
        L <- L_prop
        U <- U_prop
        qrU <- qrU_prop
        ml_out <- ml_prop
        acc$L <- acc$L + 1
      }
    }

    if (random_g) {
      g_prop <- stats::rlnorm(1, log(g_L), sqrt(pv_gL))
      ml_prop <- marginal_likelihood_outcome(y_tilde, qrU, v$s_y_x, g_prop)
      a_g <- acc_prob(
        ml_prop + log_hyper_g_n(g_prop, hyper_g_a, n) + log(g_prop) -
          (ml_out + log_hyper_g_n(g_L, hyper_g_a, n) + log(g_L))
      )
      if (stats::runif(1) < a_g) {
        g_L <- g_prop
        ml_out <- ml_prop
      }
      pv_gL <- adjust_variance(pv_gL, a_g, 0.234, i)
      acc$g_L <- acc$g_L + a_g
    }

    draw_out <- post_sample_outcome(y_tilde, qrU, v$s_y_x, g_L, l)
    rho <- draw_out$rho

    eps <- q_y - drop(U %*% rho)
    X_tilde <- Q_x - (1 / v$s_y_x) * outer(eps, v$S_yx) %*% t(solve(B))

    # (c) Treatment model update --------------------------------------------
    ml_treat_fun <- function(qrV_, V_, M_, g_) {
      if (two_comp) {
        marginal_likelihood_treatment_2c(X_tilde, B, V_, v$S_xx_inv,
                                         G_constr(c(g_, c_2c * g_), M_, p, k))
      } else {
        marginal_likelihood_treatment(X_tilde, B, qrV_, v$S_xx_inv, g_)
      }
    }

    ml_treat <- ml_treat_fun(qrV, V, M, g_M)
    M_prop <- mc3_proposal(M)
    V_prop <- cbind(iota, ZW_c[, M_prop, drop = FALSE])
    qrV_prop <- design_qr(V_prop)
    ml_prop <- ml_treat_fun(qrV_prop, V_prop, M_prop, g_M)
    log_acc <- ml_prop + model_prior(M_prop, k + p, 1, m[2]) -
      (ml_treat + model_prior(M, k + p, 1, m[2]))
    if (mh_accept(log_acc)) {
      M <- M_prop
      V <- V_prop
      qrV <- qrV_prop
      ml_treat <- ml_prop
      acc$M <- acc$M + 1
    }

    if (random_g) {
      g_prop <- stats::rlnorm(1, log(g_M), sqrt(pv_gM))
      ml_prop <- ml_treat_fun(qrV, V, M, g_prop)
      a_g <- acc_prob(
        ml_prop + log_hyper_g_n(g_prop, hyper_g_a, n) + log(g_prop) -
          (ml_treat + log_hyper_g_n(g_M, hyper_g_a, n) + log(g_M))
      )
      if (stats::runif(1) < a_g) {
        g_M <- g_prop
        ml_treat <- ml_prop
      }
      pv_gM <- adjust_variance(pv_gM, a_g, 0.234, i)
      acc$g_M <- acc$g_M + a_g
    }

    Lambda <- if (two_comp) {
      post_sample_treatment_2c(X_tilde, B, V, v$S_xx,
                               G_constr(c(g_M, c_2c * g_M), M, p, k))
    } else {
      post_sample_treatment(X_tilde, B, qrV, v$S_xx, g_M)
    }
    H <- Q_x - V %*% Lambda

    # (d) Covariance update -------------------------------------------------
    Sigma <- if (cov_prior == "IW") {
      post_sample_cov_iw(eps, H, nu)
    } else {
      post_sample_cov_cholesky(eps, H, nu, v$s_y_x, omega_a)
    }

    if (random_nu) {
      sd_nu <- sqrt(pv_nu)
      lower <- l + 1e-16
      nu_prop <- rtruncnorm_lower(nu, sd_nu, lower)
      a_nu <- acc_prob(
        log_target_nu(nu_prop, Sigma) -
          dtruncnorm_lower_log(nu_prop, nu, sd_nu, lower) -
          (log_target_nu(nu, Sigma) -
             dtruncnorm_lower_log(nu, nu_prop, sd_nu, lower))
      )
      if (stats::runif(1) < a_nu) nu <- nu_prop
      pv_nu <- adjust_variance(pv_nu, a_nu, 0.234, i)
      acc$nu <- acc$nu + a_nu
    }

    # Store -----------------------------------------------------------------
    if (i > burn && (i - burn) %% thin == 0) {
      s <- s + 1
      out_alpha[s] <- rho[1]
      out_tau[s, ] <- rho[1 + seq_len(l)]
      if (k > 0) out_beta[s, L] <- rho[-seq_len(1 + l)]
      out_Gamma[s, ] <- Lambda[1, ]
      out_Delta[s, M, ] <- Lambda[-1, , drop = FALSE]
      out_Sigma[, , s] <- Sigma
      out_L[s, ] <- L
      out_M[s, ] <- M
      out_g[s, ] <- if (two_comp) c(g_L, g_M, c_2c * g_M) else c(g_L, g_M)
      out_nu[s] <- nu
      out_r[s, ] <- r
      out_rb_mean[s, ] <- draw_out$tau_mean
      out_rb_var[s, ] <- draw_out$tau_var
      if (!is.null(out_Q)) out_Q[, , s] <- Q[, non_gauss]
    }

    if (!is.null(pb) && (i %% pb_step == 0 || i == iter)) {
      utils::setTxtProgressBar(pb, i)
    }
  }

  list(
    draws = list(
      alpha = out_alpha, tau = out_tau, beta = out_beta, Gamma = out_Gamma,
      Delta = out_Delta, Sigma = out_Sigma, L = out_L, M = out_M, g = out_g,
      nu = out_nu, r = out_r, Q = out_Q
    ),
    rb = list(mean = out_rb_mean, var = out_rb_var),
    accept = list(
      L = acc$L / iter, M = acc$M / iter,
      g_L = if (random_g) acc$g_L / iter else NA_real_,
      g_M = if (random_g) acc$g_M / iter else NA_real_,
      nu = if (random_nu) acc$nu / iter else NA_real_,
      r = ifelse(dist == "BL", acc$r / iter, NA_real_),
      Q = ifelse(dist != "gaussian", acc$Q / iter, NA_real_)
    ),
    random_nu = random_nu
  )
}
