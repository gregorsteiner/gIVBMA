#' Posterior inclusion and instrument probabilities
#'
#' For every candidate variable, `pip()` reports the posterior inclusion
#' probability in the outcome model (`PIP_L`) and the treatment model
#' (`PIP_M`), and splits the posterior mass over the four roles a candidate
#' can play:
#' * **instrument**: in the treatment model but not in the outcome model, so a
#'   valid and relevant instrument (Section 2.3 of Steiner and Steel, 2026);
#' * **both**: in both models (a covariate that is also related to the
#'   treatments);
#' * **outcome only**: only in the outcome model;
#' * **excluded**: in neither model.
#'
#' The four probabilities sum to one. Fixed instruments (supplied through the
#' third part of the formula, or as `Z` together with `W`) can only enter the
#' treatment model, so their probability of being an instrument equals their
#' `PIP_M`.
#'
#' @param object A `"givbma"` fit.
#' @param sort How to order the rows: by the probability of being an
#'   instrument (`"instrument"`, default), by `"PIP_L"`, by `"PIP_M"`, or in
#'   the original order (`"none"`).
#' @param ... Unused.
#' @return A data frame of class `"givbma_pip"` with columns `variable`, `type`
#'   (`"candidate"` or `"fixed instrument"`), `PIP_L`, `PIP_M`,
#'   `P_instrument`, `P_both`, `P_outcome_only`, `P_excluded` and `role` (the
#'   most probable of the four roles).
#' @seealso [instrument_prob()], [n_instruments()], [plot.givbma()]
#' @family posterior summaries
#' @references Steiner, G. and Steel, M. (2026). Bayesian Model Averaging in
#'   Causal Instrumental Variable Models. *Journal of Applied Econometrics*,
#'   41(5), 669--683.
#' @examples
#' data(carstensen_gundlach)
#' set.seed(1)
#' fit <- givbma(lngdpc ~ rule + malfal | maleco + lnmort + frost + humid +
#'                 latitude + eurfrac + engfrac + coast + trade,
#'               data = carstensen_gundlach, iter = 600, burn = 100)
#' pip(fit)
#' pip(fit, sort = "none")
#' @export
pip <- function(object, ...) {
  UseMethod("pip")
}

#' @rdname pip
#' @export
pip.givbma <- function(object, sort = c("instrument", "PIP_L", "PIP_M", "none"),
                       ...) {
  sort <- match.arg(sort)
  s <- object$settings
  L <- object$draws$L
  M <- object$draws$M
  p <- s$p
  k <- s$k

  Mz <- M[, seq_len(p), drop = FALSE]
  Mw <- M[, p + seq_len(k), drop = FALSE]

  fixed <- data.frame(
    variable = object$names$instruments,
    type = rep("fixed instrument", p),
    PIP_L = rep(NA_real_, p),
    PIP_M = colMeans(Mz),
    P_instrument = colMeans(Mz),
    P_both = rep(0, p),
    P_outcome_only = rep(0, p),
    P_excluded = colMeans(!Mz)
  )
  cand <- data.frame(
    variable = object$names$candidates,
    type = rep("candidate", k),
    PIP_L = colMeans(L),
    PIP_M = colMeans(Mw),
    P_instrument = colMeans(Mw & !L),
    P_both = colMeans(Mw & L),
    P_outcome_only = colMeans(!Mw & L),
    P_excluded = colMeans(!Mw & !L)
  )
  out <- rbind(fixed, cand)
  roles <- c("instrument", "both", "outcome only", "excluded")
  probs <- as.matrix(out[, c("P_instrument", "P_both", "P_outcome_only", "P_excluded")])
  out$role <- factor(roles[max.col(probs, ties.method = "first")], levels = roles)

  ord <- switch(sort,
    instrument = order(-out$P_instrument, -out$PIP_M),
    PIP_L = order(-out$PIP_L, -out$PIP_M, na.last = TRUE),
    PIP_M = order(-out$PIP_M, -out$P_instrument),
    none = seq_len(nrow(out))
  )
  out <- out[ord, , drop = FALSE]
  rownames(out) <- NULL
  attr(out, "n_draws") <- nrow(M)
  class(out) <- c("givbma_pip", "data.frame")
  out
}

#' @rdname pip
#' @param x A `"givbma_pip"` object.
#' @param digits Number of decimals.
#' @param bar Logical; draw a text bar for the probability of being an
#'   instrument.
#' @export
print.givbma_pip <- function(x, digits = 2, bar = TRUE, ...) {
  n_draws <- attr(x, "n_draws")
  cat("Posterior inclusion probabilities")
  if (!is.null(n_draws)) cat(sprintf(" (%d draws)", n_draws))
  cat("\n")
  cat("  PIP_L: outcome model   PIP_M: treatment model   P(instr.): in M but not in L\n\n")

  name <- ifelse(x$type == "fixed instrument", paste0(x$variable, "*"), x$variable)
  tab <- data.frame(
    Variable = format(name),
    PIP_L = ifelse(is.na(x$PIP_L), "  -", format_num(x$PIP_L, digits)),
    PIP_M = format_num(x$PIP_M, digits),
    `P(instr.)` = format_num(x$P_instrument, digits),
    check.names = FALSE
  )
  if (bar) tab[[" "]] <- text_bar(x$P_instrument)
  tab[["Most likely role"]] <- as.character(x$role)
  names(tab)[1] <- format("Variable", width = max(nchar(tab$Variable), 8))
  tab[[1]] <- format(tab[[1]], width = max(nchar(tab$Variable), 8))
  print(tab, row.names = FALSE, right = FALSE)
  if (any(x$type == "fixed instrument")) {
    cat("\n* fixed instrument (can only enter the treatment model)\n")
  }
  invisible(x)
}

#' Text bar of a probability
#' @noRd
text_bar <- function(prob, width = 10) {
  utf8 <- isTRUE(l10n_info()[["UTF-8"]])
  full <- if (utf8) "\u2588" else "#"
  empty <- if (utf8) "\u00b7" else "."
  n_full <- round(pmin(pmax(prob, 0), 1) * width)
  vapply(n_full, function(nf) {
    paste0(strrep(full, nf), strrep(empty, width - nf))
  }, character(1))
}

#' Posterior probability of being an instrument
#'
#' The posterior probability that each variable is a valid and relevant
#' instrument, i.e. that it is included in the treatment model but excluded
#' from the outcome model. For fixed instruments, this is the posterior
#' inclusion probability in the treatment model.
#'
#' @param object A `"givbma"` fit.
#' @param ... Unused.
#' @return A named numeric vector, in the original variable order.
#' @seealso [pip()], [n_instruments()]
#' @family posterior summaries
#' @examples
#' data(carstensen_gundlach)
#' set.seed(1)
#' fit <- givbma(lngdpc ~ rule + malfal | maleco + lnmort + frost + humid +
#'                 latitude + eurfrac + engfrac + coast + trade,
#'               data = carstensen_gundlach, iter = 600, burn = 100)
#' round(instrument_prob(fit), 2)
#' @export
instrument_prob <- function(object, ...) {
  UseMethod("instrument_prob")
}

#' @rdname instrument_prob
#' @export
instrument_prob.givbma <- function(object, ...) {
  tab <- pip(object, sort = "none")
  stats::setNames(tab$P_instrument, tab$variable)
}

#' Number of instruments: posterior and prior distribution
#'
#' Computes the posterior distribution of \eqn{N_Z}, the number of valid and
#' relevant instruments (candidates in the treatment model but not in the
#' outcome model, plus fixed instruments in the treatment model), next to the
#' distribution implied by the Beta-binomial model priors, as in Table 1 of
#' Steiner and Steel (2026). The treatment effects are identified in the
#' classical sense when \eqn{N_Z \ge l}, the number of endogenous variables;
#' the posterior probability of \eqn{N_Z < l} is reported as the probability
#' of no identification.
#'
#' The prior distribution is computed by numerical integration over the
#' Beta hyperpriors on the inclusion probabilities, so it does not use the
#' random number generator.
#'
#' @param object A `"givbma"` fit.
#' @param ... Unused.
#' @return An object of class `"givbma_ninst"`: a list with `table` (a data
#'   frame with columns `n`, `prior` and `posterior`), `l`, and the prior and
#'   posterior probabilities of no identification `p_unidentified`.
#' @seealso [pip()], [plot.givbma()]
#' @family posterior summaries
#' @examples
#' data(carstensen_gundlach)
#' set.seed(1)
#' fit <- givbma(lngdpc ~ rule + malfal | maleco + lnmort + frost + humid +
#'                 latitude + eurfrac + engfrac + coast + trade,
#'               data = carstensen_gundlach, iter = 600, burn = 100)
#' n_instruments(fit)
#' @export
n_instruments <- function(object, ...) {
  UseMethod("n_instruments")
}

#' @rdname n_instruments
#' @export
n_instruments.givbma <- function(object, ...) {
  s <- object$settings
  p <- s$p
  k <- s$k
  nz <- count_instruments(object)
  post <- tabulate(nz + 1, nbins = p + k + 1) / length(nz)
  prior <- prior_n_instruments(p, k, s$m)
  tab <- data.frame(n = 0:(p + k), prior = prior, posterior = post)
  structure(
    list(
      table = tab,
      l = s$l,
      p_unidentified = c(prior = sum(prior[seq_len(s$l)]),
                         posterior = sum(post[seq_len(s$l)]))
    ),
    class = "givbma_ninst"
  )
}

#' Number of instruments in each draw
#' @noRd
count_instruments <- function(object) {
  p <- object$settings$p
  k <- object$settings$k
  M <- object$draws$M
  L <- object$draws$L
  rowSums(M[, seq_len(p), drop = FALSE]) +
    rowSums(M[, p + seq_len(k), drop = FALSE] & !L)
}

#' Prior distribution of the number of instruments
#'
#' Given the inclusion probabilities w_L and w_M, the number of instruments is
#' Binomial(p, w_M) + Binomial(k, w_M (1 - w_L)). The Beta(1, b) hyperpriors
#' are integrated out on an equal-probability grid.
#' @noRd
prior_n_instruments <- function(p, k, m, grid = 400) {
  u <- (seq_len(grid) - 0.5) / grid
  wL <- if (k > 0) stats::qbeta(u, 1, (k - m[1]) / m[1]) else 0
  wM <- stats::qbeta(u, 1, (k + p - m[2]) / m[2])
  out <- numeric(p + k + 1)
  for (w_m in wM) {
    w_part <- if (k > 0) {
      rowMeans(vapply(wL, function(w_l) stats::dbinom(0:k, k, w_m * (1 - w_l)),
                      numeric(k + 1)))
    } else {
      1
    }
    z_part <- stats::dbinom(0:p, p, w_m)
    out <- out + stats::convolve(z_part, rev(w_part), type = "open")
  }
  out <- pmax(out / grid, 0)
  out / sum(out)
}

#' @rdname n_instruments
#' @param x A `"givbma_ninst"` object.
#' @param digits Number of decimals.
#' @export
print.givbma_ninst <- function(x, digits = 3, ...) {
  tab <- x$table
  keep <- tab$prior >= 5e-4 | tab$posterior >= 5e-4
  cat("Number of valid and relevant instruments (N_Z)\n\n")
  out <- data.frame(
    N_Z = tab$n[keep],
    Prior = format_num(tab$prior[keep], digits),
    Posterior = format_num(tab$posterior[keep], digits)
  )
  print(out, row.names = FALSE)
  if (any(!keep)) cat("(values of N_Z with prior and posterior probability below 0.0005 omitted)\n")
  cat(sprintf("\nP(N_Z < %d), no identification: prior %s, posterior %s\n",
              x$l, format_num(x$p_unidentified["prior"], digits),
              format_num(x$p_unidentified["posterior"], digits)))
  invisible(x)
}

#' Most frequently visited models
#'
#' Tabulates the posterior frequencies of the visited models.
#'
#' @param object A `"givbma"` fit.
#' @param n Number of models to show.
#' @param which `"joint"` (outcome and treatment model together),
#'   `"outcome"` or `"treatment"`.
#' @param ... Unused.
#' @return A data frame with the posterior probability of each model and the
#'   variables it includes. For joint models, the column `instruments` lists
#'   the variables in the treatment model but not in the outcome model.
#' @family posterior summaries
#' @examples
#' data(carstensen_gundlach)
#' set.seed(1)
#' fit <- givbma(lngdpc ~ rule + malfal | maleco + lnmort + frost + humid +
#'                 latitude + eurfrac + engfrac + coast + trade,
#'               data = carstensen_gundlach, iter = 600, burn = 100)
#' top_models(fit, n = 5)
#' top_models(fit, which = "treatment")
#' @export
top_models <- function(object, n = 10, which = c("joint", "outcome", "treatment"),
                       ...) {
  which <- match.arg(which)
  L <- object$draws$L
  M <- object$draws$M
  p <- object$settings$p
  vars_L <- colnames(L)
  vars_M <- colnames(M)
  collapse <- function(ind, vars) {
    apply(ind, 1, function(r) if (any(r)) paste(vars[r], collapse = ", ") else "(none)")
  }
  out_L <- collapse(L, vars_L)
  out_M <- collapse(M, vars_M)
  instr <- M
  instr[, p + seq_len(ncol(L))] <- M[, p + seq_len(ncol(L)), drop = FALSE] & !L
  out_I <- collapse(instr, vars_M)

  key <- switch(which,
    joint = paste(out_L, out_M, sep = " || "),
    outcome = out_L,
    treatment = out_M
  )
  freq <- sort(table(key), decreasing = TRUE)
  top <- names(freq)[seq_len(min(n, length(freq)))]
  first <- match(top, key)
  res <- data.frame(rank = seq_along(top),
                    probability = as.numeric(freq[top]) / length(key))
  if (which %in% c("joint", "outcome")) res$outcome_model <- out_L[first]
  if (which %in% c("joint", "treatment")) res$treatment_model <- out_M[first]
  if (which == "joint") res$instruments <- out_I[first]
  attr(res, "n_visited") <- length(freq)
  res
}
