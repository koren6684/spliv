model <- y ~ x + w | z + w

# t statistic of the instrument after taking an effect of the treatment and a
# direct effect out of the outcome
reduced_form <- function(d, beta, theta = 0, vcov = ~ unit) {
  d$rest <- d$y - beta * d$x - theta * d$direct
  abs(fixest::tstat(fixest::feols(rest ~ z + w | unit + year, d, vcov = vcov, notes = FALSE))[["z"]])
}
smallest <- function(d, beta, bound) {
  if (bound == 0) {
    return(reduced_form(d, beta))
  }
  inside <- optimize(function(theta) reduced_form(d, beta, theta), c(-bound, bound), tol = 1e-8)$objective
  min(inside, reduced_form(d, beta, -bound), reduced_form(d, beta, bound))
}
panel <- function() {
  d <- make_panel()
  z <- net_instrument(d)
  d$direct <- z / sd(z) * d$remote / mean(d$remote)
  d
}
ar <- function(d, ...) {
  spliv(model, d, fe = ~ unit + year, vcov = "cluster", cluster = ~ unit, method = "ar",
        violation_pattern = spliv_pattern("Remote", ~ remote), ...)$anderson_rubin
}

test_that("the test and its set agree with regressions", {
  d <- panel()
  for (bound in c(0, 0.2)) {
    fit <- ar(d, delta = bound)
    expect_equal(fit$p_value, 2 * pnorm(-smallest(d, 0, bound)), tolerance = 1e-6)
    expect_equal(nrow(fit$set), 1L)
    expect_equal(smallest(d, fit$set$lower, bound), qnorm(0.975), tolerance = 1e-5)
    expect_equal(smallest(d, fit$set$upper, bound), qnorm(0.975), tolerance = 1e-5)
  }
  expect_equal(ar(d, delta = 5)$p_value, 1)
})

test_that("a weak instrument gives infinite sets", {
  d <- panel()
  d$x <- d$x - 0.6 * d$z
  fit <- ar(d, delta = 0.05)
  expect_equal(nrow(fit$set), 2L)
  expect_equal(c(fit$set$lower[1], fit$set$upper[2]), c(-Inf, Inf))
  expect_equal(smallest(d, fit$set$upper[1], 0.05), qnorm(0.975), tolerance = 1e-5)
  expect_equal(smallest(d, fit$set$lower[2], 0.05), qnorm(0.975), tolerance = 1e-5)
  d$x <- rnorm(nrow(d))
  d$y <- rnorm(nrow(d))
  expect_equal(unlist(ar(d)$set, use.names = FALSE), c(-Inf, Inf))
})

test_that("the tipping point is where the test stops rejecting", {
  d <- panel()
  path <- spliv_sensitivity_path(model, d, fe = ~ unit + year, vcov = "cluster", cluster = ~ unit, method = "ar",
                                 delta_grid = c(0, 0.2), violation_pattern = spliv_pattern("Remote", ~ remote))
  expect_equal(ar(d, delta = spliv_tipping_point(path)[["x"]])$p_value, 0.05, tolerance = 1e-8)
  expect_equal(path$conf.low[2], ar(d, delta = 0.2)$set$lower)
  d$y <- rnorm(nrow(d))
  expect_equal(spliv_tipping_point(spliv_sensitivity_path(model, d, method = "ar", delta_grid = 0))[["x"]], 0)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  weak <- transform(d, x = x - 0.6 * z)
  expect_silent(plot(spliv_sensitivity_path(model, weak, method = "ar")))
})

test_that("the test needs one treatment and one instrument", {
  expect_error(spliv(y ~ x | z + z2, make_panel(), method = "ar"), "one treatment and one")
  fit <- spliv(model, make_panel(), method = "ar")
  expect_output(print(fit), "Anderson-Rubin p-value")
  expect_equal(fit$estimates$estimate, spliv(model, make_panel())$estimates$estimate)
})
