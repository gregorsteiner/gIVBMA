# Distribution helpers and small linear algebra utilities (internal).

`%||%` <- function(a, b) if (is.null(a)) b else a

#' Log multivariate gamma function
#' @noRd
lmvgamma <- function(a, p) {
  p * (p - 1) / 4 * log(pi) + sum(lgamma(a + (1 - seq_len(p)) / 2))
}

#' Log determinant of a symmetric positive definite matrix
#' @noRd
logdet_pd <- function(S) {
  2 * sum(log(diag(chol(S))))
}

#' Force exact symmetry
#' @noRd
symmetrise <- function(S) (S + t(S)) / 2

#' Draw from an inverse Wishart distribution IW(df, S)
#'
#' Parameterised as in Distributions.jl: the density is proportional to
#' `|X|^(-(df + p + 1) / 2) exp(-tr(S X^-1) / 2)`, so `X^-1 ~ W(df, S^-1)`.
#' @noRd
rinvwishart <- function(df, S) {
  Sinv <- chol2inv(chol(symmetrise(S)))
  W <- stats::rWishart(1, df, Sinv)[, , 1]
  out <- chol2inv(chol(W))
  if (!is.matrix(out)) out <- matrix(out, 1, 1)
  out
}

#' Log density of the inverse Wishart IW(df, S) at X
#' @noRd
dinvwishart_log <- function(X, df, S) {
  p <- nrow(X)
  RX <- chol(X)
  ldX <- 2 * sum(log(diag(RX)))
  ldS <- logdet_pd(S)
  tr <- sum(diag(S %*% chol2inv(RX)))
  (df / 2) * ldS - (df * p / 2) * log(2) - lmvgamma(df / 2, p) -
    ((df + p + 1) / 2) * ldX - tr / 2
}

#' Log density of the inverse gamma IG(shape, scale)
#' @noRd
dinvgamma_log <- function(x, shape, scale) {
  shape * log(scale) - lgamma(shape) - (shape + 1) * log(x) - scale / x
}

#' Draw from IG(shape, scale)
#' @noRd
rinvgamma <- function(shape, scale) {
  1 / stats::rgamma(1, shape = shape, rate = scale)
}

#' Draw from a normal distribution truncated to (lower, Inf)
#' @noRd
rtruncnorm_lower <- function(mean, sd, lower) {
  pl <- stats::pnorm(lower, mean, sd)
  u <- stats::runif(1, pl, 1)
  x <- stats::qnorm(u, mean, sd)
  if (!is.finite(x) || x <= lower) x <- lower + abs(stats::rnorm(1, 0, sd))
  x
}

#' Log density of a normal truncated to (lower, Inf)
#' @noRd
dtruncnorm_lower_log <- function(x, mean, sd, lower) {
  stats::dnorm(x, mean, sd, log = TRUE) -
    stats::pnorm(lower, mean, sd, lower.tail = FALSE, log.p = TRUE)
}

#' Draw from Beta(a, b) truncated to (lower, upper), vectorised in a and b
#' @noRd
rtruncbeta <- function(a, b, lower, upper) {
  n <- length(a)
  pl <- stats::pbeta(lower, a, b)
  pu <- stats::pbeta(upper, a, b)
  out <- stats::qbeta(stats::runif(n, pl, pu), a, b)
  bad <- !is.finite(out) | out < lower | out > upper | (pu - pl) < 1e-300
  if (any(bad)) out[bad] <- stats::runif(sum(bad), lower, upper)
  out
}

#' Draw from a matrix normal MN(M, U, V)
#'
#' `rowfactor` must be an upper-triangular matrix R with `U = R^-1 R^-T`
#' (i.e. the R factor of a QR decomposition, for `U = (V'V)^-1`), which avoids
#' forming and factorising U. V is the column covariance.
#' @noRd
rmatnorm_qr <- function(M, R, V) {
  E <- matrix(stats::rnorm(length(M)), nrow(M), ncol(M))
  M + backsolve(R, E) %*% chol(symmetrise(V))
}

#' Inverse of the logistic function
#' @noRd
inv_logit <- function(x) stats::plogis(x)

#' Centre the columns of a matrix
#' @noRd
centre_cols <- function(A, means = colMeans(A)) {
  if (ncol(A) == 0) return(A)
  sweep(A, 2, means, "-")
}

#' Coerce input to a numeric matrix with column names
#' @noRd
as_named_matrix <- function(A, prefix, n = NULL) {
  if (is.null(A)) return(NULL)
  if (is.data.frame(A)) A <- as.matrix(A)
  if (is.null(dim(A))) {
    A <- matrix(as.numeric(A), ncol = 1)
  }
  if (!is.numeric(A)) {
    stop(sprintf("`%s` must be numeric.", prefix), call. = FALSE)
  }
  storage.mode(A) <- "double"
  if (ncol(A) > 0 && is.null(colnames(A))) {
    colnames(A) <- paste0(prefix, seq_len(ncol(A)))
  }
  A
}
