#' gIVBMA: Bayesian Model Averaging in Instrumental Variable Models
#'
#' Implements gIVBMA (Steiner and Steel, 2026), which averages over sets of
#' instruments and covariates in a structural instrumental variable model.
#' Variables included in the treatment model but excluded from the outcome
#' model act as instruments, so valid and relevant instruments are selected
#' from the data and the treatment effect estimates are robust to invalid
#' instruments.
#'
#' @section Main functions:
#' * [givbma()] fits the model (formula or matrix interface).
#' * [summary.givbma()], [print.givbma()] report the results.
#' * [pip()], [instrument_prob()], [n_instruments()] and [top_models()]
#'   summarise the model uncertainty, including the posterior probability that
#'   each variable is an instrument.
#' * [rbw()] gives Rao-Blackwellised posteriors of the treatment effects.
#' * [plot.givbma()] draws the effect posteriors, role probabilities,
#'   inclusion probabilities, the number of instruments, the degree of
#'   endogeneity, trace plots and model sizes, using [theme_givbma()].
#'
#' This package is an R port of the Julia package gIVBMA.jl
#' (<https://github.com/gregorsteiner/gIVBMA.jl>).
#'
#' @references Steiner, G. and Steel, M. (2026). Bayesian Model Averaging in
#'   Causal Instrumental Variable Models. *Journal of Applied Econometrics*,
#'   41(5), 669--683.
#' @keywords internal
#' @importFrom ggplot2 .data
#' @importFrom stats coef density formula nobs quantile
"_PACKAGE"
