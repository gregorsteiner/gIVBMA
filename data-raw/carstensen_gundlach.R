# Build the `carstensen_gundlach` dataset shipped with the package.
#
# Source: test/data/Carstensen_Gundlach.csv of the gIVBMA.jl package
# (https://github.com/gregorsteiner/gIVBMA.jl), which contains the data of
# Carstensen and Gundlach (2006) as used by DiTraglia (2016).
# Missing values are coded as -999.999. Variables are renamed as in
# Section 7.1 of Steiner and Steel (2026).

raw <- read.csv("data-raw/Carstensen_Gundlach.csv", na.strings = "-999.999",
                check.names = TRUE)

carstensen_gundlach <- data.frame(
  country  = raw$country,
  lngdpc   = raw$lngdpc95,
  rule     = raw$kaufman,
  malfal   = raw$mfalrisk,
  maleco   = raw$maleco,
  lnmort   = raw$lnmort,
  frost    = raw$frost,
  humid    = raw$humid,
  latitude = raw$lat,
  eurfrac  = raw$eurfrac,
  engfrac  = raw$engfrac,
  coast    = raw$landsea,
  trade    = raw$frarom
)
carstensen_gundlach <- carstensen_gundlach[stats::complete.cases(carstensen_gundlach), ]
rownames(carstensen_gundlach) <- NULL

usethis::use_data(carstensen_gundlach, overwrite = TRUE)
