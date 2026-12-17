# gIVBMA

<!-- badges: start -->
[![R-CMD-check](https://github.com/gregorsteiner/gIVBMA/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/gregorsteiner/gIVBMA/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

Bayesian model averaging in instrumental variable models, in R.

gIVBMA averages over which candidate variables enter the outcome equation and
which enter the treatment equation of a structural IV model. Variables that
enter the treatment equation but not the outcome equation act as instruments,
so valid and relevant instruments are selected from the data, and the
treatment effect estimates are robust to invalid instruments. The method is
described in Steiner and Steel (2026); this package is an R port of the Julia
package [gIVBMA.jl](https://github.com/gregorsteiner/gIVBMA.jl), with
additional summaries and plots.

## Installation

```r
# install.packages("remotes")
remotes::install_github("gregorsteiner/gIVBMA")
```

## Example

```r
library(gIVBMA)

# Outcome ~ endogenous variables | candidate instruments or covariates
fit <- givbma(
  lngdpc ~ rule + malfal |
    maleco + lnmort + frost + humid + latitude + eurfrac + engfrac + coast + trade,
  data = carstensen_gundlach,
  dist = c("gaussian", "gaussian", "BL")   # malfal is a proportion
)

fit                          # treatment effects and likely instruments
summary(fit)                 # full summary
pip(fit)                     # inclusion and instrument probabilities
n_instruments(fit)           # number of instruments, identification
rbw(fit)                     # Rao-Blackwellised effect posteriors

plot(fit)                         # effect posteriors
plot(fit, type = "instruments")   # role of each variable
plot(fit, type = "pip")           # inclusion probabilities
```

Fixed instruments, which may only enter the treatment equation, go in a third
part of the formula: `y ~ x | covariates | instruments`. A matrix interface,
`givbma(y, X, Z, W)`, mirrors the Julia package.

The main options are the prior on g (`g_prior = "BRIC"` or `"hyper-g/n"`), the
covariance prior (`cov_prior = "IW"` or `"Cholesky"`), non-Gaussian outcomes
and treatments (`dist`: `"gaussian"`, `"PLN"` for Poisson-log-normal counts,
`"BL"` for Beta-logistic proportions), and the two-component g-prior for fixed
instruments (`two_comp = TRUE`). See `vignette("gIVBMA")` for a full
walkthrough.

## Citation

If you use this package, please cite:

Steiner, G. and Steel, M. (2026). Bayesian Model Averaging in Causal
Instrumental Variable Models. *Journal of Applied Econometrics*, 41(5),
669–683.
