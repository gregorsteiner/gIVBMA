#' Geography or institutions? Data of Carstensen and Gundlach (2006)
#'
#' Cross-country data on income, institutions, malaria and potential
#' instruments for 44 countries, used in Section 7.1 of Steiner and Steel
#' (2026) and by DiTraglia (2016). Variables are named as in the paper;
#' countries with missing values have been removed.
#'
#' @format A data frame with 44 rows and 13 variables:
#' \describe{
#'   \item{country}{Country name.}
#'   \item{lngdpc}{Log real GDP per capita in 1995 (outcome).}
#'   \item{rule}{Average governance indicator measuring the quality of
#'     institutions (endogenous).}
#'   \item{malfal}{Proportion of the population at risk of malaria
#'     transmission in 1994 (endogenous; a proportion in \[0, 1\]).}
#'   \item{maleco}{Malaria ecology: stability of malaria transmission.}
#'   \item{lnmort}{Log historical settler mortality.}
#'   \item{frost}{Winter frost levels.}
#'   \item{humid}{Maximum temperature during peak humidity.}
#'   \item{latitude}{Latitude (distance from the equator).}
#'   \item{eurfrac}{Proportion of Western Europeans.}
#'   \item{engfrac}{Proportion of English speakers.}
#'   \item{coast}{Proximity to the coast.}
#'   \item{trade}{Predicted trade share.}
#' }
#' @source The test data of gIVBMA.jl
#'   (<https://github.com/gregorsteiner/gIVBMA.jl>), originally from
#'   Carstensen and Gundlach (2006). See `data-raw/carstensen_gundlach.R` in
#'   the package sources.
#' @references
#' Carstensen, K. and Gundlach, E. (2006). The Primacy of Institutions
#' Reconsidered: Direct Income Effects of Malaria Prevalence. *The World Bank
#' Economic Review*, 20(3), 309--339.
#'
#' DiTraglia, F. J. (2016). Using invalid instruments on purpose: Focused
#' moment selection and averaging for GMM. *Journal of Econometrics*, 195(2),
#' 187--208.
#' @examples
#' data(carstensen_gundlach)
#' str(carstensen_gundlach)
"carstensen_gundlach"
