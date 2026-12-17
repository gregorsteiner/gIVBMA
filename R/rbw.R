#' Rao-Blackwellised posterior of the treatment effects
#'
#' Estimates the marginal posterior of each treatment effect \eqn{\tau_j} as a
#' mixture of normals: at every stored iteration, the conditional posterior of
#' \eqn{\tau} given the other parameters and the outcome model is normal
#' (equation (5) of Steiner and Steel, 2026), and averaging these conditional
#' densities over the draws gives a smoother and more precise estimate of the
#' marginal posterior than a histogram of the draws.
#'
#' The component means and variances are computed inside the sampler, so
#' `rbw()` is instant.
#'
#' @param object A `"givbma"` fit.
#' @param ... Unused.
#' @return An object of class `"givbma_rbw"`: a list with matrices `mean` and
#'   `sd` (draws x endogenous variables) of the mixture components. It has
#'   methods for [print()], [summary()], [mean()], [stats::quantile()],
#'   [stats::density()] and [plot()].
#' @seealso [givbma()], [plot.givbma_rbw()]
#' @family posterior summaries
#' @examples
#' data(carstensen_gundlach)
#' set.seed(1)
#' fit <- givbma(lngdpc ~ rule + malfal | maleco + lnmort + frost + humid +
#'                 latitude + eurfrac + engfrac + coast + trade,
#'               data = carstensen_gundlach, iter = 600, burn = 100)
#' post <- rbw(fit)
#' post
#' mean(post)
#' quantile(post, c(0.05, 0.5, 0.95))
#' head(density(post))
#' plot(post)
#' @export
rbw <- function(object, ...) {
  UseMethod("rbw")
}

#' @rdname rbw
#' @export
rbw.givbma <- function(object, ...) {
  structure(
    list(mean = object$rb$mean, sd = sqrt(object$rb$var)),
    class = "givbma_rbw"
  )
}

#' Mixture CDF for one variable
#' @noRd
mix_cdf <- function(t, mu, sd) mean(stats::pnorm(t, mu, sd))

#' Mixture quantile for one variable
#' @noRd
mix_quantile <- function(prob, mu, sd) {
  if (prob <= 0) return(-Inf)
  if (prob >= 1) return(Inf)
  lo <- min(mu - 10 * sd)
  hi <- max(mu + 10 * sd)
  stats::uniroot(function(t) mix_cdf(t, mu, sd) - prob, c(lo, hi),
                 tol = 1e-10)$root
}

#' @rdname rbw
#' @param x A `"givbma_rbw"` object.
#' @export
mean.givbma_rbw <- function(x, ...) {
  colMeans(x$mean)
}

#' @rdname rbw
#' @param probs Numeric vector of probabilities.
#' @export
quantile.givbma_rbw <- function(x, probs = c(0.025, 0.5, 0.975), ...) {
  out <- vapply(seq_len(ncol(x$mean)), function(j) {
    vapply(probs, mix_quantile, numeric(1), mu = x$mean[, j], sd = x$sd[, j])
  }, numeric(length(probs)))
  out <- matrix(out, nrow = length(probs))
  dimnames(out) <- list(paste0(format(100 * probs, trim = TRUE), "%"),
                        colnames(x$mean))
  out
}

#' @rdname rbw
#' @param n Number of grid points per variable.
#' @param from,to Optional range of the grid (recycled over variables). By
#'   default it covers the 0.05% to 99.95% quantiles.
#' @return For `density()`, a data frame with columns `variable`, `x` and
#'   `density`.
#' @export
density.givbma_rbw <- function(x, n = 512, from = NULL, to = NULL, ...) {
  vars <- colnames(x$mean)
  res <- lapply(seq_along(vars), function(j) {
    mu <- x$mean[, j]
    sd <- x$sd[, j]
    lo <- from %||% mix_quantile(0.0005, mu, sd)
    hi <- to %||% mix_quantile(0.9995, mu, sd)
    grid <- seq(lo, hi, length.out = n)
    dens <- vapply(grid, function(t) mean(stats::dnorm(t, mu, sd)), numeric(1))
    data.frame(variable = vars[j], x = grid, density = dens)
  })
  out <- do.call(rbind, res)
  out$variable <- factor(out$variable, levels = vars)
  out
}

#' @rdname rbw
#' @param level Width of the credible interval.
#' @return For `summary()`, a data frame with the posterior mean, standard
#'   deviation, median, equal-tailed credible interval and the posterior
#'   probability that the effect is positive.
#' @export
summary.givbma_rbw <- function(object, level = 0.95, ...) {
  alpha <- (1 - level) / 2
  m <- colMeans(object$mean)
  second <- colMeans(object$sd^2 + object$mean^2)
  q <- quantile(object, c(alpha, 0.5, 1 - alpha))
  p_pos <- vapply(seq_along(m), function(j) {
    1 - mix_cdf(0, object$mean[, j], object$sd[, j])
  }, numeric(1))
  out <- data.frame(
    mean = m,
    sd = sqrt(pmax(second - m^2, 0)),
    median = q[2, ],
    lower = q[1, ],
    upper = q[3, ],
    p_positive = p_pos,
    row.names = colnames(object$mean)
  )
  attr(out, "level") <- level
  class(out) <- c("givbma_effects", "data.frame")
  out
}

#' @export
print.givbma_effects <- function(x, digits = 3, ...) {
  level <- attr(x, "level") %||% 0.95
  ci <- sprintf("[%s, %s]", format_num(x$lower, digits), format_num(x$upper, digits))
  tab <- data.frame(
    Mean = format_num(x$mean, digits),
    SD = format_num(x$sd, digits),
    Median = format_num(x$median, digits),
    CI = ci,
    `P(>0)` = format_num(x$p_positive, 2),
    row.names = rownames(x),
    check.names = FALSE
  )
  names(tab)[4] <- sprintf("%g%% CI", 100 * level)
  print(tab, right = TRUE)
  invisible(x)
}

#' @rdname rbw
#' @export
print.givbma_rbw <- function(x, ...) {
  cat("Rao-Blackwellised posterior of the treatment effects\n")
  cat(sprintf("(mixture of %d normal components per effect)\n\n", nrow(x$mean)))
  print(summary(x, ...))
  invisible(x)
}

#' Format numbers with a fixed number of decimals
#' @noRd
format_num <- function(x, digits = 3) {
  out <- formatC(x, format = "f", digits = digits)
  out[is.na(x)] <- ""
  out
}
