#' Bayesian model averaging in instrumental variable models
#'
#' Fits gIVBMA (Steiner and Steel, 2026): a structural model for an outcome
#' and one or more endogenous treatments, averaging over which candidate
#' variables enter the outcome model (L) and which enter the treatment model
#' (M). A candidate that is in M but not in L acts as an instrument, so the
#' method selects valid and relevant instruments from the data. Posterior
#' draws are obtained with the Gibbs sampler of Algorithm 1 in the paper.
#'
#' @section Model:
#' The sampling model is
#' \deqn{y = \alpha + X\tau + W_L\beta_L + \epsilon,}
#' \deqn{X = \Gamma + [Z : W]_M\Delta_M + H,}
#' where \eqn{(\epsilon, H)} are jointly normal with structural covariance
#' \eqn{\Sigma}. The endogenous variables `X` are always in the outcome
#' model. Candidates `W` may enter either model. Fixed instruments `Z` (if
#' any) may only enter the treatment model. An intercept is always included;
#' do not add one yourself. Non-Gaussian outcomes or treatments are handled
#' through a latent Gaussian representation (Section 2.4 of the paper).
#'
#' @section Specifying variables:
#' With the formula method, use a two- or three-part formula
#' `y ~ x1 + x2 | c1 + c2 + c3 | z1 + z2`:
#' * part 1: outcome and endogenous variables;
#' * part 2: candidates, which may be instruments or covariates (use `1` for
#'   none);
#' * part 3 (optional): fixed instruments, which may only enter the treatment
#'   model.
#'
#' Factors are expanded into dummy variables and each dummy is treated as a
#' separate candidate.
#'
#' With the default method, give the outcome `y`, the endogenous variables
#' `X`, and either one matrix `Z` (all of whose columns may enter both
#' models) or two matrices `Z` (fixed instruments) and `W` (candidates). This
#' mirrors `givbma(y, X, Z)` and `givbma(y, X, Z, W)` of the Julia package
#' gIVBMA.jl.
#'
#' @section Practical advice:
#' The priors on the regression coefficients include the intercept and the
#' covariance prior is centred at the identity matrix, so it is advisable to
#' centre and standardise the Gaussian components of the outcome and the
#' treatments, or at least choose units in which their variances are of
#' order one (Section 3 of the paper).
#'
#' @param y For the default method, a numeric outcome vector. For the formula
#'   method, see `formula`.
#' @param formula A [Formula::Formula()] of the form
#'   `y ~ endogenous | candidates` or `y ~ endogenous | candidates | instruments`.
#' @param data A data frame containing the variables in `formula`.
#' @param subset An optional vector specifying a subset of observations.
#' @param na.action A function to handle missing values (default
#'   [stats::na.omit()]).
#' @param X A numeric vector or matrix of endogenous variables (treatments).
#' @param Z A numeric matrix. If `W` is `NULL`, the candidates (all of which may
#'   enter both models). Otherwise, the fixed instruments, which may only
#'   enter the treatment model.
#' @param W An optional numeric matrix of candidates that may enter both models.
#' @param iter Total number of MCMC iterations.
#' @param burn Number of initial iterations discarded as burn-in. The sampler
#'   returns `(iter - burn) / thin` draws.
#' @param thin Thinning interval for the stored draws.
#' @param dist Character vector of length `1 + ncol(X)` with the distribution of
#'   the outcome and of each endogenous variable: `"gaussian"` (default),
#'   `"PLN"` (Poisson-log-normal, alias `"poisson"`) or `"BL"` (Beta-logistic,
#'   alias `"beta"`). Case is ignored. A single value is recycled.
#' @param g_prior Prior on the g hyperparameters: `"BRIC"` (fixed,
#'   \eqn{g_L = \max(n, (k + l + 1)^2)}, \eqn{g_M = \max(n, (k + p + 1)^2)}) or
#'   `"hyper-g/n"` (random, Liang et al., 2008).
#' @param hyper_g_a The `a` parameter of the hyper-g/n prior (`a > 2`).
#' @param two_comp Logical; use the two-component g-prior of Hahn et al. (2018)
#'   in the treatment model, which shrinks the fixed instruments differently
#'   from the candidates. Only available with a single endogenous variable and
#'   fixed instruments.
#' @param m Length-2 vector of prior mean model sizes for the outcome and the
#'   treatment model. Defaults to `c(k/2, (k + p)/2)`, where `k` is the number of
#'   candidates and `p` the number of fixed instruments.
#' @param cov_prior Prior on the structural covariance: `"IW"` (inverse
#'   Wishart) or `"Cholesky"` (the Cholesky-based prior of Section 3.2).
#' @param nu Degrees of freedom of the inverse Wishart prior. If `NULL`
#'   (default), it gets an Exponential(1) hyperprior shifted by `l + 1`.
#' @param omega_a Prior variance of the scaled residual covariance
#'   \eqn{a_{yx}} (Cholesky prior only). Larger values express weaker prior
#'   belief in exogeneity.
#' @param r_prior A function returning the log prior density of the dispersion
#'   parameter of Beta-logistic variables. Defaults to an Exponential(1) prior.
#' @param keep_latent Logical; store the draws of the latent Gaussian
#'   representation of non-Gaussian variables (memory: `n * S` per variable).
#' @param progress Logical; show a progress bar.
#' @param ... Arguments passed from the formula method to the default method.
#'
#' @return An object of class `"givbma"`, a list with elements
#' \describe{
#'   \item{`draws`}{Posterior draws: `alpha` (vector), `tau` (S x l), `beta`
#'     (S x k, zero when excluded), `Gamma` (S x l), `Delta` (S x (p+k) x l),
#'     `Sigma` ((l+1) x (l+1) x S), `L` (S x k logical), `M` (S x (p+k)
#'     logical; fixed instruments first), `g` (S x 2, or S x 3 with
#'     `two_comp`), `nu`, `r` (S x (l+1)) and, if requested, `Q`.}
#'   \item{`rb`}{Means and variances of the conditional posteriors of
#'     \eqn{\tau}, used by [rbw()].}
#'   \item{`accept`}{Acceptance rates of the Metropolis-Hastings steps.}
#'   \item{`data`}{The data as supplied.}
#'   \item{`names`, `settings`, `call`}{Variable names, prior and sampler
#'     settings, and the call.}
#' }
#' Use [summary()][summary.givbma], [pip()], [rbw()] and
#' [plot()][plot.givbma] to explore it.
#'
#' @references
#' Steiner, G. and Steel, M. (2026). Bayesian Model Averaging in Causal
#' Instrumental Variable Models. *Journal of Applied Econometrics*, 41(5),
#' 669--683.
#'
#' Hahn, P. R., He, J. and Lopes, H. F. (2018). Bayesian factor model
#' shrinkage for linear IV regression with many instruments. *Journal of
#' Business & Economic Statistics*, 36(2), 278--287.
#'
#' Liang, F., Paulo, R., Molina, G., Clyde, M. A. and Berger, J. O. (2008).
#' Mixtures of g priors for Bayesian variable selection. *Journal of the
#' American Statistical Association*, 103(481), 410--423.
#'
#' @seealso [summary.givbma()], [pip()], [instrument_prob()],
#'   [n_instruments()], [rbw()], [plot.givbma()]
#'
#' @examples
#' data(carstensen_gundlach)
#'
#' # rule and malfal are endogenous; all other variables may be instruments
#' # or covariates. malfal is a proportion, so we model it as Beta-logistic.
#' set.seed(1)
#' fit <- givbma(
#'   lngdpc ~ rule + malfal |
#'     maleco + lnmort + frost + humid + latitude + eurfrac + engfrac +
#'     coast + trade,
#'   data = carstensen_gundlach,
#'   dist = c("gaussian", "gaussian", "BL"),
#'   iter = 600, burn = 100
#' )
#' fit
#' summary(fit)
#' pip(fit)
#'
#' # The same model with the matrix interface
#' cg <- carstensen_gundlach
#' set.seed(1)
#' fit2 <- givbma(cg$lngdpc, cbind(rule = cg$rule, malfal = cg$malfal),
#'                as.matrix(cg[, 5:13]), dist = c("gaussian", "gaussian", "BL"),
#'                iter = 600, burn = 100)
#' all.equal(coef(fit), coef(fit2))
#' @export
givbma <- function(y, ...) {
  UseMethod("givbma")
}

#' @rdname givbma
#' @export
givbma.formula <- function(formula, data, subset, na.action = stats::na.omit,
                           ...) {
  cl <- match.call()
  f <- Formula::Formula(formula)
  nparts <- length(f)
  if (nparts[1] != 1 || !(nparts[2] %in% c(2, 3))) {
    stop("`formula` must have the form `y ~ endogenous | candidates` or ",
         "`y ~ endogenous | candidates | instruments`.", call. = FALSE)
  }

  mf <- match.call(expand.dots = FALSE)
  keep <- match(c("formula", "data", "subset", "na.action"), names(mf), 0L)
  mf <- mf[c(1L, keep)]
  mf$formula <- f
  mf$na.action <- na.action
  mf$drop.unused.levels <- TRUE
  mf[[1L]] <- quote(stats::model.frame)
  mf <- eval(mf, parent.frame())

  y <- stats::model.response(mf, "numeric")
  if (is.null(y)) stop("`formula` needs an outcome on the left-hand side.", call. = FALSE)

  rhs_matrix <- function(part) {
    tt <- stats::terms(f, rhs = part, lhs = 0)
    mm <- stats::model.matrix(tt, mf)
    mm <- mm[, colnames(mm) != "(Intercept)", drop = FALSE]
    attr(mm, "assign") <- NULL
    attr(mm, "contrasts") <- NULL
    mm
  }
  X <- rhs_matrix(1)
  cand <- rhs_matrix(2)
  instr <- if (nparts[2] == 3) rhs_matrix(3) else NULL
  if (ncol(X) == 0) stop("No endogenous variables in `formula`.", call. = FALSE)

  fit <- if (is.null(instr)) {
    givbma.default(y, X, cand, ...)
  } else {
    givbma.default(y, X, instr, cand, ...)
  }
  fit$call <- cl
  fit$formula <- f
  fit$na.action <- attr(mf, "na.action")
  fit$names$outcome <- all.vars(stats::formula(f, rhs = 0))[1]
  fit
}

#' @rdname givbma
#' @export
givbma.default <- function(y, X, Z, W = NULL,
                           iter = 2000, burn = 1000, thin = 1,
                           dist = "gaussian",
                           g_prior = c("BRIC", "hyper-g/n"),
                           hyper_g_a = 3,
                           two_comp = FALSE,
                           m = NULL,
                           cov_prior = c("IW", "Cholesky"),
                           nu = NULL,
                           omega_a = 1,
                           r_prior = function(r) stats::dexp(r, 1, log = TRUE),
                           keep_latent = FALSE,
                           progress = interactive(),
                           ...) {
  cl <- match.call()
  g_prior <- match.arg(g_prior)
  cov_prior <- match.arg(cov_prior)

  if (!is.numeric(y) || !is.null(dim(y)) && ncol(as.matrix(y)) != 1) {
    stop("`y` must be a numeric vector.", call. = FALSE)
  }
  if (missing(Z) || is.null(Z)) stop("`Z` must be supplied.", call. = FALSE)
  y <- as.numeric(y)
  n <- length(y)
  if (is.null(dim(X)) && is.name(substitute(X))) {
    X <- matrix(as.numeric(X), ncol = 1, dimnames = list(NULL, deparse(substitute(X))))
  }
  X <- as_named_matrix(X, "X")
  Z <- as_named_matrix(Z, "Z")
  W <- as_named_matrix(W, "W")

  single <- is.null(W)
  if (single) {
    # All columns of Z may enter both models
    W <- Z
    Z <- matrix(0, n, 0)
  }
  l <- ncol(X)
  p <- ncol(Z)
  k <- ncol(W)

  # ---- checks ----
  for (nm in c("X", "Z", "W")) {
    A <- get(nm)
    if (nrow(A) != n) {
      stop(sprintf("`%s` must have the same number of rows as the length of `y`.", nm),
           call. = FALSE)
    }
  }
  if (anyNA(y) || anyNA(X) || anyNA(Z) || anyNA(W)) {
    stop("Missing values are not allowed; remove them first ",
         "(the formula method does this via `na.action`).", call. = FALSE)
  }
  if (p + k == 0) {
    stop("At least one candidate or instrument is required.", call. = FALSE)
  }
  nms <- c(colnames(X), colnames(Z), colnames(W))
  if (anyDuplicated(nms)) {
    stop("Variable names must be unique across `X`, `Z` and `W`.", call. = FALSE)
  }
  check_count <- function(x, nm) {
    if (!(length(x) == 1 && is.numeric(x) && is.finite(x) && x >= 0 && x == round(x))) {
      stop(sprintf("`%s` must be a non-negative whole number.", nm), call. = FALSE)
    }
  }
  check_count(iter, "iter")
  check_count(burn, "burn")
  check_count(thin, "thin")
  if (thin < 1) stop("`thin` must be at least 1.", call. = FALSE)
  if (burn >= iter) stop("`burn` must be smaller than `iter`.", call. = FALSE)
  if (floor((iter - burn) / thin) < 1) stop("No draws would be stored.", call. = FALSE)

  dist <- normalise_dist(dist, l)
  check_dist_data(cbind(y, X), dist, c("y", colnames(X)))

  if (two_comp) {
    if (l > 1) {
      stop("The two-component g-prior is only available with a single ",
           "endogenous variable.", call. = FALSE)
    }
    if (p == 0) {
      stop("The two-component g-prior requires fixed instruments ",
           "(supply both `Z` and `W`, or a three-part formula).", call. = FALSE)
    }
  }
  if (!(is.numeric(hyper_g_a) && length(hyper_g_a) == 1 && hyper_g_a > 2)) {
    stop("`hyper_g_a` must be a number greater than 2.", call. = FALSE)
  }
  if (!is.null(nu) && !(is.numeric(nu) && length(nu) == 1 && nu > l)) {
    stop(sprintf("`nu` must be NULL or a number greater than %d.", l), call. = FALSE)
  }
  if (!(is.numeric(omega_a) && length(omega_a) == 1 && omega_a > 0)) {
    stop("`omega_a` must be a positive number.", call. = FALSE)
  }
  if (!is.function(r_prior)) stop("`r_prior` must be a function.", call. = FALSE)

  if (is.null(m)) m <- c(k / 2, (k + p) / 2)
  if (!(is.numeric(m) && length(m) == 2)) {
    stop("`m` must be a numeric vector of length 2.", call. = FALSE)
  }
  if (k > 0 && !(m[1] > 0 && m[1] < k)) {
    stop(sprintf("`m[1]` must lie strictly between 0 and %d.", k), call. = FALSE)
  }
  if (!(m[2] > 0 && m[2] < k + p)) {
    stop(sprintf("`m[2]` must lie strictly between 0 and %d.", k + p), call. = FALSE)
  }

  ones <- rep(1, n)
  if (qr(cbind(ones, X, centre_cols(W)))$rank < 1 + l + k ||
      qr(cbind(ones, centre_cols(Z), centre_cols(W)))$rank < 1 + p + k) {
    stop("One of the design matrices [1 : X : W] or [1 : Z : W] does not have ",
         "full column rank.", call. = FALSE)
  }

  res <- givbma_mcmc(
    y = y, X = X, Z = Z, W = W, iter = iter, burn = burn, thin = thin,
    dist = dist, two_comp = two_comp, g_prior = g_prior,
    hyper_g_a = hyper_g_a, m = m, cov_prior = cov_prior, nu = nu,
    omega_a = omega_a, r_prior = r_prior, keep_latent = keep_latent,
    progress = progress
  )

  d <- res$draws
  colnames(d$tau) <- colnames(X)
  colnames(d$Gamma) <- colnames(X)
  colnames(d$beta) <- colnames(W)
  colnames(d$L) <- colnames(W)
  colnames(d$M) <- c(colnames(Z), colnames(W))
  dimnames(d$Delta) <- list(NULL, c(colnames(Z), colnames(W)), colnames(X))
  dimnames(d$Sigma) <- list(c("y", colnames(X)), c("y", colnames(X)), NULL)
  colnames(d$g) <- if (two_comp) c("g_L", "g_M", "g_M_instruments") else c("g_L", "g_M")
  colnames(d$r) <- c("y", colnames(X))
  colnames(res$rb$mean) <- colnames(res$rb$var) <- colnames(X)

  structure(
    list(
      draws = d,
      rb = res$rb,
      accept = res$accept,
      data = list(y = y, X = X, Z = Z, W = W,
                  Z_means = colMeans(Z), W_means = colMeans(W)),
      names = list(outcome = "y", endogenous = colnames(X),
                   instruments = colnames(Z), candidates = colnames(W)),
      settings = list(
        n = n, l = l, p = p, k = k, single = single,
        iter = iter, burn = burn, thin = thin, n_draws = length(d$alpha),
        dist = stats::setNames(dist, c("y", colnames(X))),
        g_prior = g_prior, hyper_g_a = hyper_g_a, two_comp = two_comp,
        m = m, cov_prior = cov_prior, nu = nu, random_nu = res$random_nu,
        omega_a = omega_a, r_prior = r_prior
      ),
      call = cl
    ),
    class = "givbma"
  )
}

#' Standardise the `dist` argument
#' @noRd
normalise_dist <- function(dist, l) {
  if (!is.character(dist)) stop("`dist` must be a character vector.", call. = FALSE)
  if (length(dist) == 1) dist <- rep(dist, l + 1)
  if (length(dist) != l + 1) {
    stop(sprintf("`dist` must have one element for the outcome and each of the %d endogenous variable(s), i.e. length %d.",
                 l, l + 1), call. = FALSE)
  }
  key <- tolower(dist)
  map <- c(gaussian = "gaussian", normal = "gaussian",
           pln = "PLN", poisson = "PLN",
           bl = "BL", beta = "BL")
  bad <- !(key %in% names(map))
  if (any(bad)) {
    stop("Unknown distribution(s) in `dist`: ",
         paste(unique(dist[bad]), collapse = ", "),
         ". Use \"gaussian\", \"PLN\" or \"BL\".", call. = FALSE)
  }
  unname(map[key])
}

#' Check that the data are compatible with the chosen distributions
#' @noRd
check_dist_data <- function(YX, dist, nms) {
  for (j in seq_along(dist)) {
    x <- YX[, j]
    if (dist[j] == "PLN" && any(x < 0 | x != round(x))) {
      stop(sprintf("`%s` is modelled as Poisson-log-normal but is not a non-negative count.",
                   nms[j]), call. = FALSE)
    }
    if (dist[j] == "BL" && any(x < 0 | x > 1)) {
      stop(sprintf("`%s` is modelled as Beta-logistic but has values outside [0, 1].",
                   nms[j]), call. = FALSE)
    }
  }
  invisible(TRUE)
}
