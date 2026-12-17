# A hand-built fit with known model draws, to test the summaries exactly.
fake_fit <- function() {
  L <- cbind(a = c(TRUE, FALSE, FALSE, FALSE), b = c(TRUE, TRUE, FALSE, FALSE))
  M <- cbind(z = c(TRUE, TRUE, TRUE, FALSE),
             a = c(TRUE, TRUE, FALSE, FALSE),
             b = c(FALSE, TRUE, TRUE, FALSE))
  structure(
    list(
      draws = list(L = L, M = M),
      names = list(outcome = "y", endogenous = "x", instruments = "z",
                   candidates = c("a", "b")),
      settings = list(p = 1, k = 2, l = 1, m = c(1, 1.5))
    ),
    class = "givbma"
  )
}

test_that("pip() splits the posterior mass over the four roles", {
  tab <- pip(fake_fit(), sort = "none")
  expect_s3_class(tab, "givbma_pip")
  expect_equal(tab$variable, c("z", "a", "b"))
  expect_equal(tab$PIP_L, c(NA, 0.25, 0.5))
  expect_equal(tab$PIP_M, c(0.75, 0.5, 0.5))
  # a: draws (L,M) = (T,T), (F,T), (F,F), (F,F)
  expect_equal(unlist(tab[2, c("P_instrument", "P_both", "P_outcome_only", "P_excluded")]),
               c(P_instrument = 0.25, P_both = 0.25, P_outcome_only = 0, P_excluded = 0.5))
  # b: (T,F), (T,T), (F,T), (F,F)
  expect_equal(unlist(tab[3, c("P_instrument", "P_both", "P_outcome_only", "P_excluded")]),
               c(P_instrument = 0.25, P_both = 0.25, P_outcome_only = 0.25, P_excluded = 0.25))
  roles <- tab[, c("P_instrument", "P_both", "P_outcome_only", "P_excluded")]
  expect_equal(rowSums(roles), rep(1, 3))
  expect_equal(as.character(tab$role), c("instrument", "excluded", "instrument"))
  expect_equal(instrument_prob(fake_fit()), c(z = 0.75, a = 0.25, b = 0.25))
  expect_output(print(tab), "fixed instrument")
})

test_that("n_instruments() counts instruments per draw", {
  # draws: z+a(M not L: a in L) -> 1; z + a + b(b in L) -> 2;
  #        z + b -> 2; none -> 0
  ni <- n_instruments(fake_fit())
  expect_equal(ni$table$posterior, c(0.25, 0.25, 0.5, 0))
  expect_equal(unname(ni$p_unidentified["posterior"]), 0.25)
  expect_equal(sum(ni$table$prior), 1)
  expect_output(print(ni), "no identification")
})

test_that("top_models() tabulates visited models", {
  tm <- top_models(fake_fit(), which = "treatment")
  expect_equal(sum(tm$probability), 1)
  expect_equal(nrow(tm), 4)
  tj <- top_models(fake_fit(), n = 2)
  expect_named(tj, c("rank", "probability", "outcome_model", "treatment_model",
                     "instruments"))
})

test_that("print, summary and extractors work on a real fit", {
  fit <- quick_fit()
  expect_output(print(fit), "Treatment effects")
  s <- summary(fit)
  expect_s3_class(s, "summary.givbma")
  expect_named(s, c("effects", "variables", "call", "level"))
  expect_named(s$effects, c("mean", "sd", "lower", "upper"))
  expect_equal(s$variables$P_instrument, pip(fit)$P_instrument)
  expect_output(print(s), "P\\(instrument\\)")
  expect_named(coef(fit), c("rule", "malfal"))
  expect_equal(coef(fit, type = "draws"), colMeans(fit$draws$tau))
  df <- as.data.frame(fit)
  expect_equal(nrow(df), 200)
  expect_true(all(c("tau[rule]", "alpha", "L[maleco]", "M[trade]", "nu") %in% names(df)))
  eff <- summary(rbw(fit))
  expect_true(all(eff$lower < eff$mean & eff$mean < eff$upper))
  expect_s3_class(formula(fit), "Formula")
})

test_that("all plot types return ggplot objects that build", {
  fit <- quick_fit(dist = c("gaussian", "gaussian", "BL"),
                   g_prior = "hyper-g/n")
  types <- c("effect", "instruments", "pip", "n_instruments", "endogeneity",
             "trace", "model_size")
  for (tp in types) {
    g <- plot(fit, type = tp)
    expect_s3_class(g, "ggplot")
    expect_no_error(ggplot2::ggplot_build(g))
  }
  expect_s3_class(plot(fit, draws = TRUE), "ggplot")
  expect_s3_class(plot(fit, type = "endogeneity", measure = "correlation"), "ggplot")
  expect_s3_class(plot(fit, type = "endogeneity", measure = "ratio"), "ggplot")
  E <- endogeneity_draws(fit)
  expect_equal(unname(E[, "rule"]), unname(fit$draws$Sigma[1, 2, ]))
  expect_s3_class(plot(rbw(fit)), "ggplot")
  expect_s3_class(plot(pip(fit), type = "pip"), "ggplot")
  expect_s3_class(plot(n_instruments(fit)), "ggplot")
  expect_s3_class(ggplot2::autoplot(fit, type = "instruments"), "ggplot")
  expect_s3_class(theme_givbma(grid = "both"), "theme")
})
