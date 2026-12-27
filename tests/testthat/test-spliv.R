model <- y ~ x + w | z + w

test_that("without a direct effect, the results are those of fixest", {
  d <- make_panel()
  for (v in c("iid", "hc1", "cluster")) {
    truth <- fixest::feols(y ~ w | unit + year | x ~ z, d, notes = FALSE,
                           vcov = switch(v, iid = "iid", hc1 = "hetero", cluster = ~ region))
    fit <- spliv(model, d, fe = ~ unit + year, vcov = v, cluster = if (v == "cluster") ~ region)
    expect_equal(fit$estimates$estimate, coef(truth)[["fit_x"]], tolerance = 1e-8)
    expect_equal(fit$estimates$std.error, fixest::se(truth)[["fit_x"]], tolerance = 1e-8)
  }
})

test_that("models with several treatments, instruments and transformations work", {
  d <- make_panel()
  d$x2 <- d$z2 + rnorm(nrow(d))
  d$positive <- exp(d$y / 4)
  truth <- fixest::feols(log(positive) ~ I(w^2) | x + x2 ~ z + z2, d, notes = FALSE)
  fit <- spliv(log(positive) ~ x + x2 + I(w^2) | z + z2 + I(w^2), d)
  treatments <- c("fit_x", "fit_x2")
  expect_equal(fit$estimates$estimate, unname(coef(truth)[treatments]), tolerance = 1e-8)
  expect_equal(fit$estimates$std.error, unname(fixest::se(truth)[treatments]), tolerance = 1e-8)
})

test_that("uci is the union of refitted intervals", {
  d <- make_panel()
  z <- net_instrument(d)
  both <- sapply(c(-0.2, 0.2), function(theta) refit(d, theta * z / sd(z), ~ region))
  fit <- spliv(model, d, fe = ~ unit + year, vcov = "cluster", cluster = ~ region, delta = 0.2)
  expect_equal(interval(fit), c(min(both[1, ]), max(both[2, ])), tolerance = 1e-8)

  # One-sided bounds, in units of the instrument
  one_sided <- spliv(model, d, fe = ~ unit + year, vcov = "hc1", delta = cbind(0, 0.1), scale_instrument = "none")
  both <- sapply(c(0, 0.1), function(theta) refit(d, theta * z))
  expect_equal(interval(one_sided), c(min(both[1, ]), max(both[2, ])), tolerance = 1e-8)
})

test_that("ltz shifts the estimate by the prior mean and adds the prior variance", {
  d <- make_panel()
  z <- net_instrument(d)
  base <- spliv(model, d, fe = ~ unit + year)
  moved <- d
  moved$y <- d$y - z / sd(z)
  shift <- base$estimates$estimate - spliv(model, moved, fe = ~ unit + year)$estimates$estimate
  fit <- spliv(model, d, fe = ~ unit + year, method = "ltz", prior = list(mu = 0.1, Omega = 0.04))
  expect_equal(fit$estimates$estimate, base$estimates$estimate - 0.1 * shift, tolerance = 1e-8)
  expect_equal(fit$estimates$std.error, sqrt(base$estimates$std.error^2 + 0.04 * shift^2), tolerance = 1e-8)
})

test_that("rows with missing values are dropped as in fixest", {
  d <- make_panel()
  d$y[3] <- NA
  d$year[10] <- NA
  d$region[20] <- NA
  truth <- fixest::feols(y ~ w | unit + year | x ~ z, d, vcov = ~ region, notes = FALSE)
  fit <- spliv(model, d, fe = ~ unit + year, vcov = "cluster", cluster = d$region)
  expect_equal(fit$nobs, nrow(d) - 3)
  expect_equal(fit$estimates$std.error, fixest::se(truth)[["fit_x"]], tolerance = 1e-8)
})

test_that("the Anderson-Rubin set inverts the test of the reduced form", {
  d <- make_panel()
  ar <- spliv(model, d, fe = ~ unit + year, vcov = "hc1")$anderson_rubin
  statistic <- function(beta) fixest::tstat(fixest::feols(I(y - beta * x) ~ z + w | unit + year, d, vcov = "hetero", notes = FALSE))[["z"]]
  expect_equal(abs(c(statistic(ar$lower), statistic(ar$upper))), rep(qnorm(0.975), 2), tolerance = 1e-6)
  weak <- transform(d, x = x - 0.6 * z)
  ar <- suppressWarnings(spliv(model, weak, fe = ~ unit + year))$anderson_rubin
  expect_true(any(is.infinite(unlist(ar))))
})

test_that("problems with the model are reported", {
  d <- make_panel()
  d$copy <- 2 * d$w
  d$fixed <- d$unit^2
  expect_error(spliv(y ~ x, d), "must have the form")
  expect_error(spliv(y ~ x | nothing, d), "Not found")
  expect_error(spliv(y ~ x | z + unit, d, fe = ~ unit), "instrument unit")
  expect_warning(spliv(y ~ x + fixed | z + fixed, d, fe = ~ unit), "fixed effects: fixed")
  expect_error(spliv(y ~ x + z2 | z, d), "2 treatments but only 1")
  expect_error(spliv(model, d, vcov = "cluster"), "needs `cluster`")
  expect_error(spliv(model, d, delta = -1), "non-negative")
  expect_error(spliv(model, d, delta = "0.1"), "must be a number")
  expect_error(spliv(model, d, fe = ~ units), "Not found.*units")
  expect_error(spliv(model, d, vcov = "cluster", cluster = ~ state), "Not found.*state")
  expect_error(spliv(model, d, delta = 0.1, prior = list(mu = 0, Omega = 1)), "instead of `delta`")
  expect_warning(spliv(y ~ x + w + copy | z + w + copy, d), "collinear.*copy")
  expect_warning(spliv(model, transform(d, x = rnorm(nrow(d)))), "Weak first stage")
})

test_that("fits print", {
  d <- make_panel()
  expect_output(print(spliv(model, d, delta = 0.1, violation_pattern = spliv_pattern("Remote", ~ remote))),
                "Remote, effective weight")
})
