#' Plot a gIVBMA fit
#'
#' Visualises the posterior of a [givbma()] fit with ggplot2. Every plot
#' returns a `ggplot` object, so it can be modified with further layers,
#' scales or themes.
#'
#' Available plots (`type`):
#' * `"effect"` (default): Rao-Blackwellised posterior densities of the
#'   treatment effects with shaded credible intervals.
#' * `"instruments"`: for each variable, the posterior probabilities of its
#'   four roles (instrument, in both models, outcome model only, excluded),
#'   sorted by the probability of being an instrument.
#' * `"pip"`: posterior inclusion probabilities in the outcome model (L) and
#'   the treatment model (M).
#' * `"n_instruments"`: prior and posterior distribution of the number of
#'   valid and relevant instruments.
#' * `"endogeneity"`: posterior densities of the covariances
#'   \eqn{\sigma_{yx}} between the outcome error and each treatment error
#'   (\eqn{\sigma_{12}, \dots, \sigma_{1,l+1}} in Table 3 of Steiner and
#'   Steel, 2026), one panel per treatment. Zero means no endogeneity.
#' * `"trace"`: trace plots of the treatment effects, model sizes and random
#'   hyperparameters.
#' * `"model_size"`: posterior distribution of the outcome and treatment model
#'   sizes.
#'
#' @param x A `"givbma"` fit (or, for the other methods, the output of
#'   [rbw()], [pip()] or [n_instruments()]).
#' @param object A `"givbma"` fit (for `autoplot()`).
#' @param type Which plot to draw; see Details.
#' @param level Width of the shaded credible interval (`"effect"`).
#' @param ... Further options for some plot types:
#'   * `type = "effect"`: `level` (width of the shaded credible interval,
#'     default 0.95) and `draws` (logical; add a histogram of the raw draws
#'     behind the Rao-Blackwellised density).
#'   * `type = "endogeneity"`: `measure`, one of `"covariance"` (default; the
#'     elements of \eqn{\sigma_{yx}}), `"ratio"` (the elements of the
#'     \eqn{l}-vector \eqn{\Sigma_{xx}^{-1}\sigma_{yx}}, which is the scalar
#'     covariance ratio \eqn{\sigma_{yx}/\sigma_{xx}} in Figure 2 of Steiner and
#'     Steel, 2026, when \eqn{l = 1}) or `"correlation"` (the correlations of
#'     the outcome and treatment errors).
#' @return A `ggplot` object.
#' @seealso [theme_givbma()], [pip()], [rbw()], [n_instruments()]
#' @examples
#' data(carstensen_gundlach)
#' set.seed(1)
#' fit <- givbma(lngdpc ~ rule + malfal | maleco + lnmort + frost + humid +
#'                 latitude + eurfrac + engfrac + coast + trade,
#'               data = carstensen_gundlach, iter = 600, burn = 100)
#' plot(fit)
#' plot(fit, type = "instruments")
#' plot(fit, type = "pip")
#' plot(fit, type = "n_instruments")
#' plot(fit, type = "endogeneity")
#' plot(fit, type = "trace")
#' plot(fit, type = "model_size")
#'
#' # Plots are ggplot objects and can be modified
#' plot(fit, type = "instruments") + ggplot2::labs(title = NULL)
#' @export
plot.givbma <- function(x, type = c("effect", "instruments", "pip",
                                    "n_instruments", "endogeneity", "trace",
                                    "model_size"),
                        ...) {
  type <- match.arg(type)
  switch(type,
    effect = plot_effect(rbw(x), draws_tau = x$draws$tau, ...),
    instruments = plot_roles(pip(x)),
    pip = plot_pip(pip(x)),
    n_instruments = plot_ninst(n_instruments(x)),
    endogeneity = plot_endogeneity(x, ...),
    trace = plot_trace(x),
    model_size = plot_model_size(x)
  )
}

#' @rdname plot.givbma
#' @exportS3Method ggplot2::autoplot
autoplot.givbma <- function(object, ...) {
  plot.givbma(object, ...)
}

#' @rdname plot.givbma
#' @export
plot.givbma_rbw <- function(x, level = 0.95, ...) {
  plot_effect(x, level = level, ...)
}

#' @rdname plot.givbma
#' @export
plot.givbma_pip <- function(x, type = c("instruments", "pip"), ...) {
  type <- match.arg(type)
  if (type == "instruments") plot_roles(x) else plot_pip(x)
}

#' @rdname plot.givbma
#' @export
plot.givbma_ninst <- function(x, ...) {
  plot_ninst(x)
}

# ---------------------------------------------------------------------------
# Internal plot builders
# ---------------------------------------------------------------------------

#' Treatment effect densities
#' @noRd
plot_effect <- function(rb, level = 0.95, draws = FALSE, draws_tau = NULL, ...) {
  col <- givbma_colours()
  dens <- stats::density(rb)
  smry <- summary(rb, level = level)
  smry$variable <- factor(rownames(smry), levels = levels(dens$variable))

  lower <- smry$lower[match(dens$variable, smry$variable)]
  upper <- smry$upper[match(dens$variable, smry$variable)]
  shade <- dens[dens$x >= lower & dens$x <= upper, , drop = FALSE]

  g <- ggplot2::ggplot(dens, ggplot2::aes(x = .data$x, y = .data$density))

  if (isTRUE(draws) && !is.null(draws_tau)) {
    raw <- data.frame(
      variable = factor(rep(colnames(draws_tau), each = nrow(draws_tau)),
                        levels = levels(dens$variable)),
      x = as.vector(draws_tau)
    )
    g <- g + ggplot2::geom_histogram(
      data = raw, ggplot2::aes(x = .data$x, y = ggplot2::after_stat(density)),
      inherit.aes = FALSE, bins = 40, fill = "#efefef", colour = "white",
      linewidth = 0.3
    )
  }

  axis <- ggplot2::element_line(colour = col[["reference"]], linewidth = 0.4)
  g +
    ggplot2::geom_area(data = shade, fill = col[["posterior"]], alpha = 0.15) +
    ggplot2::geom_line(colour = col[["posterior"]], linewidth = 1.1,
                       lineend = "round") +
    ggplot2::facet_wrap(~variable, scales = "free") +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.05))) +
    ggplot2::labs(
      title = "Treatment effects",
      subtitle = sprintf("Rao-Blackwellised posterior; shaded: %g%% credible interval",
                         100 * level),
      x = "Treatment effect", y = "Posterior density"
    ) +
    theme_givbma(grid = "none") +
    ggplot2::theme(axis.line = axis, axis.ticks = axis,
                   axis.ticks.length = ggplot2::unit(3, "pt"))
}

#' Common probability axis
#' @noRd
prob_scale_x <- function(expand = c(0, 0.02)) {
  ggplot2::scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.25, 0.5, 0.75, 1),
                              labels = c("0", "", "0.5", "", "1"),
                              expand = ggplot2::expansion(mult = expand))
}

#' Stacked role probabilities
#' @noRd
plot_roles <- function(tab) {
  col <- givbma_colours()
  roles <- c("instrument", "both", "outcome only", "excluded")
  ord <- tab$variable[order(tab$P_instrument, tab$PIP_M)]
  label <- function(v, type) ifelse(type == "fixed instrument", paste0(v, "*"), v)
  ylab <- stats::setNames(label(tab$variable, tab$type), tab$variable)

  long <- data.frame(
    variable = factor(rep(tab$variable, 4), levels = ord),
    role = factor(rep(roles, each = nrow(tab)), levels = rev(roles)),
    prob = c(tab$P_instrument, tab$P_both, tab$P_outcome_only, tab$P_excluded)
  )
  lab <- data.frame(
    variable = factor(tab$variable, levels = ord),
    prob = tab$P_instrument,
    text = formatC(tab$P_instrument, format = "f", digits = 2)
  )
  lab <- lab[lab$prob >= 0.14, , drop = FALSE]

  caption <- if (any(tab$type == "fixed instrument")) {
    "* fixed instrument (can only enter the treatment model)"
  } else {
    NULL
  }

  ggplot2::ggplot(long, ggplot2::aes(y = .data$variable, x = .data$prob,
                                     fill = .data$role)) +
    ggplot2::geom_col(width = 0.62, colour = "white", linewidth = 0.5) +
    ggplot2::geom_text(data = lab,
                       ggplot2::aes(y = .data$variable, x = 0.015, label = .data$text),
                       inherit.aes = FALSE, hjust = 0, colour = "white",
                       size = 3.1, fontface = "bold") +
    ggplot2::scale_fill_manual(values = col[roles], breaks = roles,
                               labels = c("Instrument (M, not L)", "Both models",
                                          "Outcome model only", "Excluded")) +
    prob_scale_x() +
    ggplot2::scale_y_discrete(labels = ylab) +
    ggplot2::labs(
      title = "Which variables act as instruments?",
      x = "Posterior probability", y = NULL, caption = caption
    ) +
    theme_givbma(grid = "none") +
    ggplot2::theme(axis.text.y = ggplot2::element_text(colour = "#191919"))
}

#' Dumbbell plot of PIP_L and PIP_M
#' @noRd
plot_pip <- function(tab) {
  col <- givbma_colours()
  ord <- tab$variable[order(tab$PIP_M, -tab$PIP_L)]
  label <- ifelse(tab$type == "fixed instrument", paste0(tab$variable, "*"), tab$variable)
  ylab <- stats::setNames(label, tab$variable)
  long <- data.frame(
    variable = factor(rep(tab$variable, 2), levels = ord),
    model = factor(rep(c("Treatment model (M)", "Outcome model (L)"), each = nrow(tab)),
                   levels = c("Treatment model (M)", "Outcome model (L)")),
    prob = c(tab$PIP_M, tab$PIP_L)
  )
  seg <- data.frame(variable = factor(tab$variable, levels = ord),
                    from = tab$PIP_L, to = tab$PIP_M)
  seg <- seg[!is.na(seg$from), , drop = FALSE]
  caption <- if (any(tab$type == "fixed instrument")) {
    "* fixed instrument (can only enter the treatment model)"
  } else {
    NULL
  }

  ggplot2::ggplot(long[!is.na(long$prob), ],
                  ggplot2::aes(x = .data$prob, y = .data$variable)) +
    ggplot2::geom_vline(xintercept = 0.5, colour = col[["reference"]],
                        linewidth = 0.4, linetype = "22") +
    ggplot2::geom_segment(data = seg,
                          ggplot2::aes(x = .data$from, xend = .data$to,
                                       y = .data$variable, yend = .data$variable),
                          inherit.aes = FALSE, colour = "#d9d9d9", linewidth = 0.8) +
    ggplot2::geom_point(ggplot2::aes(fill = .data$model), shape = 21,
                        colour = "white", stroke = 0.8, size = 3.2) +
    ggplot2::scale_fill_manual(values = c(`Treatment model (M)` = col[["treatment"]],
                                          `Outcome model (L)` = col[["outcome"]])) +
    prob_scale_x(expand = c(0.02, 0.02)) +
    ggplot2::scale_y_discrete(labels = ylab) +
    ggplot2::labs(
      title = "Posterior inclusion probabilities",
      x = "Posterior inclusion probability", y = NULL, caption = caption
    ) +
    theme_givbma(grid = "x") +
    ggplot2::theme(axis.text.y = ggplot2::element_text(colour = "#191919"))
}

#' Prior and posterior of the number of instruments
#' @noRd
plot_ninst <- function(ninst) {
  col <- givbma_colours()
  tab <- ninst$table
  keep <- tab$prior >= 1e-3 | tab$posterior >= 1e-3
  rng <- range(tab$n[keep])
  tab <- tab[tab$n >= rng[1] & tab$n <= rng[2], , drop = FALSE]
  long <- data.frame(
    n = rep(tab$n, 2),
    which = factor(rep(c("Prior", "Posterior"), each = nrow(tab)),
                   levels = c("Prior", "Posterior")),
    prob = c(tab$prior, tab$posterior)
  )
  l <- ninst$l
  subtitle <- sprintf("Posterior probability of no identification (fewer than %d): %s",
                      l, formatC(ninst$p_unidentified[["posterior"]], format = "f", digits = 3))

  g <- ggplot2::ggplot(long, ggplot2::aes(x = .data$n, y = .data$prob,
                                          fill = .data$which)) +
    ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.72),
                      width = 0.68, colour = "white", linewidth = 0.4) +
    ggplot2::scale_fill_manual(values = c(Prior = col[["prior"]],
                                          Posterior = col[["posterior"]])) +
    ggplot2::scale_x_continuous(breaks = seq(rng[1], rng[2])) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.05))) +
    ggplot2::labs(title = "Number of valid and relevant instruments",
                  subtitle = subtitle, x = expression(N[Z]), y = "Probability") +
    theme_givbma(grid = "y")
  if (l - 0.5 > rng[1]) {
    g <- g + ggplot2::geom_vline(xintercept = l - 0.5, colour = col[["reference"]],
                                 linewidth = 0.4, linetype = "22") +
      ggplot2::annotate("text", x = l - 0.45, y = Inf, label = "identified",
                        hjust = 0, vjust = 1.5, size = 3, colour = col[["ink2"]])
  }
  g
}

#' Endogeneity draws, one column per endogenous variable
#'
#' `"covariance"`: the covariances sigma_yx between the outcome and treatment
#' errors (the off-diagonal elements sigma_12, ..., sigma_1(l+1) of Sigma).
#' `"ratio"`: the elements of the l-vector Sigma_xx^{-1} sigma_yx.
#' `"correlation"`: the error correlations.
#' @noRd
endogeneity_draws <- function(object,
                              measure = c("covariance", "ratio", "correlation")) {
  measure <- match.arg(measure)
  Sig <- object$draws$Sigma
  l <- object$settings$l
  out <- t(vapply(seq_len(dim(Sig)[3]), function(s) {
    S <- Sig[, , s]
    switch(measure,
      covariance = S[-1, 1],
      ratio = variances(S)$a,
      correlation = S[-1, 1] / sqrt(S[1, 1] * diag(S)[-1])
    )
  }, numeric(l)))
  if (l == 1) out <- matrix(out, ncol = 1)
  colnames(out) <- object$names$endogenous
  out
}

#' Endogeneity plot
#' @noRd
plot_endogeneity <- function(object,
                             measure = c("covariance", "ratio", "correlation"),
                             ...) {
  measure <- match.arg(measure)
  col <- givbma_colours()
  E <- endogeneity_draws(object, measure)
  df <- data.frame(
    variable = factor(rep(colnames(E), each = nrow(E)), levels = colnames(E)),
    value = as.vector(E)
  )
  xlab <- switch(measure,
    covariance = expression("Covariance of outcome and treatment errors, " * sigma[yx]),
    ratio = expression("Element of the covariance ratio " * Sigma[xx]^-1 * sigma[yx]),
    correlation = "Correlation of outcome and treatment errors"
  )
  axis <- ggplot2::element_line(colour = col[["reference"]], linewidth = 0.4)
  ggplot2::ggplot(df, ggplot2::aes(x = .data$value)) +
    ggplot2::geom_vline(xintercept = 0, colour = col[["reference"]],
                        linewidth = 0.4, linetype = "22") +
    ggplot2::geom_density(colour = col[["posterior"]], fill = col[["posterior"]],
                          alpha = 0.1, linewidth = 1.1) +
    ggplot2::facet_wrap(~variable, scales = "free") +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.05))) +
    ggplot2::labs(title = "Degree of endogeneity",
                  subtitle = "Posterior density; zero means no endogeneity",
                  x = xlab, y = "Posterior density") +
    theme_givbma(grid = "none") +
    ggplot2::theme(axis.line = axis, axis.ticks = axis,
                   axis.ticks.length = ggplot2::unit(3, "pt"))
}

#' Trace plots
#' @noRd
plot_trace <- function(object) {
  col <- givbma_colours()
  d <- object$draws
  s <- object$settings
  series <- list()
  for (j in seq_len(s$l)) {
    series[[paste0("tau: ", object$names$endogenous[j])]] <- d$tau[, j]
  }
  if (s$k > 0) series[["Outcome model size |L|"]] <- rowSums(d$L)
  series[["Treatment model size |M|"]] <- rowSums(d$M)
  series[["Number of instruments"]] <- count_instruments(object)
  if (s$g_prior == "hyper-g/n") {
    series[["log g_L"]] <- log(d$g[, 1])
    series[["log g_M"]] <- log(d$g[, 2])
  }
  if (isTRUE(s$random_nu)) series[["nu"]] <- d$nu
  series[["sigma_y|x"]] <- apply(d$Sigma, 3, function(S) variances(S)$s_y_x)
  for (j in which(s$dist == "BL")) {
    series[[paste0("r: ", names(s$dist)[j])]] <- d$r[, j]
  }

  df <- data.frame(
    iteration = rep(s$burn + s$thin * seq_along(d$alpha), length(series)),
    series = factor(rep(names(series), each = length(d$alpha)),
                    levels = names(series)),
    value = unlist(series, use.names = FALSE)
  )
  ggplot2::ggplot(df, ggplot2::aes(x = .data$iteration, y = .data$value)) +
    ggplot2::geom_line(colour = col[["posterior"]], linewidth = 0.25) +
    ggplot2::facet_wrap(~series, scales = "free_y", ncol = 2) +
    ggplot2::labs(title = "Trace plots", subtitle = "Stored draws after burn-in",
                  x = "Iteration", y = NULL) +
    theme_givbma(grid = "y")
}

#' Model size distributions
#' @noRd
plot_model_size <- function(object) {
  col <- givbma_colours()
  d <- object$draws
  s <- object$settings
  sizes <- list(`Treatment model (M)` = rowSums(d$M))
  if (s$k > 0) sizes <- c(list(`Outcome model (L)` = rowSums(d$L)), sizes)
  df <- do.call(rbind, lapply(names(sizes), function(nm) {
    tb <- table(sizes[[nm]])
    data.frame(model = nm, size = as.integer(names(tb)),
               prob = as.numeric(tb) / length(sizes[[nm]]))
  }))
  df$model <- factor(df$model, levels = names(sizes))
  ggplot2::ggplot(df, ggplot2::aes(x = .data$size, y = .data$prob,
                                   fill = .data$model)) +
    ggplot2::geom_col(width = 0.68, colour = "white", linewidth = 0.4,
                      show.legend = FALSE) +
    ggplot2::scale_fill_manual(values = c(`Outcome model (L)` = col[["outcome"]],
                                          `Treatment model (M)` = col[["treatment"]])) +
    ggplot2::facet_wrap(~model, scales = "free_x") +
    ggplot2::scale_x_continuous(breaks = function(r) {
      seq(ceiling(r[1]), floor(r[2]))
    }) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.05))) +
    ggplot2::labs(title = "Model sizes",
                  x = "Number of included variables", y = "Probability") +
    theme_givbma(grid = "y")
}
