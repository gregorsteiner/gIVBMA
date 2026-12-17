#' Print a gIVBMA fit
#'
#' A compact overview of a [givbma()] fit: the model, the sampler settings,
#' the Rao-Blackwellised treatment effect estimates and the most likely
#' instruments. Use [summary()][summary.givbma] for the full set of results.
#'
#' @param x A `"givbma"` fit.
#' @param digits Number of decimals.
#' @param ... Unused.
#' @return `x`, invisibly.
#' @export
print.givbma <- function(x, digits = 3, ...) {
  s <- x$settings
  cat("gIVBMA fit:", x$names$outcome, "on",
      paste(x$names$endogenous, collapse = ", "), "\n")
  cat(sprintf("  n = %d, %d candidate%s, %d fixed instrument%s\n",
              s$n, s$k, if (s$k == 1) "" else "s",
              s$p, if (s$p == 1) "" else "s"))
  cat(sprintf("  %d draws (iter = %d, burn = %d, thin = %d)\n",
              s$n_draws, s$iter, s$burn, s$thin))
  cat("  ", describe_priors(s), "\n\n", sep = "")

  cat("Treatment effects (Rao-Blackwellised posterior):\n")
  print(summary(rbw(x)), digits = digits)

  ip <- instrument_prob(x)
  ip <- sort(ip[ip >= 0.5], decreasing = TRUE)
  cat("\nLikely instruments (P > 0.5): ")
  if (length(ip)) {
    cat(paste0(names(ip), " (", format_num(ip, 2), ")", collapse = ", "), "\n")
  } else {
    cat("none\n")
  }
  cat("\nUse summary() or pip() for inclusion probabilities, plot() for figures.\n")
  invisible(x)
}

#' One-line description of the prior settings
#' @noRd
describe_priors <- function(s) {
  dist <- paste(paste0(names(s$dist), ": ", s$dist), collapse = ", ")
  nu <- if (isTRUE(s$random_nu)) "random nu" else sprintf("nu = %g", s$nu)
  cov <- if (s$cov_prior == "IW") {
    sprintf("inverse Wishart (%s)", nu)
  } else {
    sprintf("Cholesky (%s, omega_a = %g)", nu, s$omega_a)
  }
  g <- if (s$g_prior == "BRIC") "BRIC g-prior" else sprintf("hyper-g/n prior (a = %g)", s$hyper_g_a)
  if (s$two_comp) g <- paste(g, "with two components")
  sprintf("Priors: %s; covariance %s\n  Distributions: %s", g, cov, dist)
}

#' Summarise a gIVBMA fit
#'
#' Reports the two main results of a [givbma()] fit: the treatment effects
#' (Rao-Blackwellised posterior mean, standard deviation and credible
#' interval) and, for every candidate, the posterior inclusion probabilities
#' in the outcome and treatment models and the posterior probability of being
#' an instrument. See [pip()], [n_instruments()] and [plot.givbma()] for more
#' detail.
#'
#' @param object A `"givbma"` fit.
#' @param level Width of the credible intervals.
#' @param ... Unused.
#' @return An object of class `"summary.givbma"`, a list with elements
#'   `effects` (a data frame with columns `mean`, `sd`, `lower` and `upper`,
#'   one row per treatment), `variables` (a data frame with columns
#'   `variable`, `type`, `PIP_L`, `PIP_M` and `P_instrument`, sorted by
#'   `P_instrument`), `call` and `level`.
#' @seealso [givbma()], [pip()], [rbw()]
#' @examples
#' data(carstensen_gundlach)
#' set.seed(1)
#' fit <- givbma(lngdpc ~ rule + malfal | maleco + lnmort + frost + humid +
#'                 latitude + eurfrac + engfrac + coast + trade,
#'               data = carstensen_gundlach, iter = 600, burn = 100)
#' smry <- summary(fit)
#' smry
#' smry$effects
#' @export
summary.givbma <- function(object, level = 0.95, ...) {
  eff <- summary(rbw(object), level = level)
  effects <- data.frame(mean = eff$mean, sd = eff$sd,
                        lower = eff$lower, upper = eff$upper,
                        row.names = rownames(eff))
  pp <- pip(object)
  variables <- data.frame(variable = pp$variable, type = pp$type,
                          PIP_L = pp$PIP_L, PIP_M = pp$PIP_M,
                          P_instrument = pp$P_instrument)
  structure(
    list(effects = effects, variables = variables, call = object$call,
         level = level),
    class = "summary.givbma"
  )
}

#' @rdname summary.givbma
#' @param x A `"summary.givbma"` object.
#' @param digits Number of decimals.
#' @export
print.summary.givbma <- function(x, digits = 3, ...) {
  cat("Call:\n")
  print(x$call)

  cat("\nTreatment effects:\n")
  e <- x$effects
  tab <- data.frame(
    Mean = format_num(e$mean, digits),
    SD = format_num(e$sd, digits),
    CI = sprintf("[%s, %s]", format_num(e$lower, digits),
                 format_num(e$upper, digits)),
    row.names = rownames(e)
  )
  names(tab)[3] <- sprintf("%g%% CI", 100 * x$level)
  print(tab, right = TRUE)

  cat("\nCandidates:\n")
  v <- x$variables
  fixed <- v$type == "fixed instrument"
  vt <- data.frame(
    Variable = ifelse(fixed, paste0(v$variable, "*"), v$variable),
    PIP_L = ifelse(is.na(v$PIP_L), "-", format_num(v$PIP_L, 2)),
    PIP_M = format_num(v$PIP_M, 2),
    `P(instrument)` = format_num(v$P_instrument, 2),
    check.names = FALSE
  )
  vt$Variable <- format(vt$Variable, width = 8)
  names(vt)[1] <- format("Variable", width = nchar(vt$Variable[1]))
  print(vt, row.names = FALSE, right = TRUE)
  cat("\nPIP_L, PIP_M: inclusion probability in the outcome and treatment model.\n")
  cat("P(instrument): probability of being in the treatment but not the outcome model.\n")
  if (any(fixed)) cat("* fixed instrument (can only enter the treatment model)\n")
  invisible(x)
}

#' Extract treatment effect estimates
#'
#' @param object A `"givbma"` fit.
#' @param type `"rb"` (default) for the Rao-Blackwellised posterior mean, or
#'   `"draws"` for the mean of the raw draws.
#' @param ... Unused.
#' @return A named vector of posterior means of the treatment effects.
#' @export
coef.givbma <- function(object, type = c("rb", "draws"), ...) {
  type <- match.arg(type)
  if (type == "rb") colMeans(object$rb$mean) else colMeans(object$draws$tau)
}

#' @rdname coef.givbma
#' @export
nobs.givbma <- function(object, ...) {
  object$settings$n
}

#' @rdname coef.givbma
#' @param x A `"givbma"` fit.
#' @export
formula.givbma <- function(x, ...) {
  x$formula
}

#' Posterior draws as a data frame
#'
#' Returns the stored posterior draws in wide format, one row per draw, for
#' use with other MCMC tools (e.g. `coda::as.mcmc(as.matrix(...))` or
#' `posterior::as_draws_df()`).
#'
#' @param x A `"givbma"` fit.
#' @param row.names,optional Unused; for compatibility with the generic.
#' @param ... Unused.
#' @return A data frame with columns `.draw`, `tau[...]`, `alpha`, `beta[...]`,
#'   `Gamma[...]`, `L[...]`, `M[...]`, `sigma[i,j]` (lower triangle of
#'   \eqn{\Sigma}), `g_L`, `g_M`, `nu`, and `r[...]` for Beta-logistic
#'   variables.
#' @examples
#' data(carstensen_gundlach)
#' set.seed(1)
#' fit <- givbma(lngdpc ~ rule + malfal | maleco + lnmort + frost + humid +
#'                 latitude + eurfrac + engfrac + coast + trade,
#'               data = carstensen_gundlach, iter = 600, burn = 100)
#' head(as.data.frame(fit))
#' @export
as.data.frame.givbma <- function(x, row.names = NULL, optional = FALSE, ...) {
  d <- x$draws
  s <- x$settings
  with_names <- function(A, prefix) {
    A <- as.matrix(A)
    if (ncol(A) == 0) return(NULL)
    colnames(A) <- paste0(prefix, "[", colnames(A), "]")
    as.data.frame(A, check.names = FALSE)
  }
  vn <- dimnames(d$Sigma)[[1]]
  low <- which(lower.tri(diag(length(vn)), diag = TRUE), arr.ind = TRUE)
  low <- low[order(low[, 2], low[, 1]), , drop = FALSE]
  sig <- vapply(seq_len(nrow(low)), function(i) d$Sigma[low[i, 1], low[i, 2], ],
                numeric(dim(d$Sigma)[3]))
  sig <- matrix(sig, ncol = nrow(low))
  colnames(sig) <- sprintf("sigma[%s,%s]", vn[low[, 1]], vn[low[, 2]])

  parts <- list(
    data.frame(.draw = seq_along(d$alpha)),
    with_names(d$tau, "tau"),
    data.frame(alpha = d$alpha),
    with_names(d$beta, "beta"),
    with_names(d$Gamma, "Gamma"),
    with_names(d$L, "L"),
    with_names(d$M, "M"),
    as.data.frame(sig, check.names = FALSE),
    as.data.frame(d$g),
    data.frame(nu = d$nu),
    with_names(d$r[, s$dist == "BL", drop = FALSE], "r")
  )
  do.call(cbind, parts[!vapply(parts, is.null, logical(1))])
}
