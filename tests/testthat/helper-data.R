cg_formula <- lngdpc ~ rule + malfal |
  maleco + lnmort + frost + humid + latitude + eurfrac + engfrac + coast + trade

cg_matrices <- function() {
  cg <- carstensen_gundlach
  list(
    y = cg$lngdpc,
    X = cbind(rule = cg$rule, malfal = cg$malfal),
    Z = as.matrix(cg[, c("maleco", "lnmort", "frost", "humid", "latitude",
                         "eurfrac", "engfrac", "coast", "trade")])
  )
}

# A small, fast fit used by several tests
quick_fit <- function(...) {
  set.seed(123)
  givbma(cg_formula, data = carstensen_gundlach, iter = 300, burn = 100,
         progress = FALSE, ...)
}
