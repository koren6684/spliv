model <- y ~ x + w | z + w

test_that("paths repeat spliv() and the tipping point is exact", {
  d <- make_panel()
  p <- spliv_pattern("Remote", ~ remote)
  for (m in c("uci", "ltz")) {
    path <- spliv_sensitivity_path(model, d, fe = ~ unit, method = m, delta_grid = c(0, 0.1), violation_pattern = p)
    fit <- spliv(model, d, fe = ~ unit, method = m, delta = 0.1, violation_pattern = p)
    expect_equal(unlist(path[2, c("conf.low", "conf.high")], use.names = FALSE), interval(fit))
    tip <- spliv_tipping_point(path)[["x"]]
    at_tip <- interval(spliv(model, d, fe = ~ unit, method = m, delta = tip, violation_pattern = p))
    expect_lt(min(abs(at_tip)), 1e-6)
  }
  expect_equal(attr(path, "residual_outcome_sd"), sd(resid(fixest::feols(y ~ w | unit, d))), tolerance = 1e-8)
})

test_that("a result that already includes zero has a tipping point of zero", {
  d <- make_panel()
  d$y <- rnorm(nrow(d))
  path <- spliv_sensitivity_path(model, d, delta_grid = 0)
  expect_equal(spliv_tipping_point(path)[["x"]], 0)
  expect_error(spliv_tipping_point(1), "must come from")
  expect_error(spliv_sensitivity_path(model, d, delta_grid = -1), "non-negative")
})

test_that("surfaces repeat paths", {
  d <- make_panel()
  zone <- function(reach) spliv_pattern("Zone", function(data) data$remote < reach)
  s <- spliv_sensitivity_surface(model, d, delta_grid = c(0, 0.1), pattern = zone, pattern_values = c(0.3, 0.6))
  path <- spliv_sensitivity_path(model, d, delta_grid = c(0, 0.1), violation_pattern = zone(0.6))
  expect_equal(s$conf.low[s$x == 0.6], path$conf.low)
  expect_equal(attr(s, "tipping_point")$delta[2], spliv_tipping_point(path)[["x"]])
  l <- spliv_sensitivity_surface(model, d, method = "ltz", delta_grid = c(0, 0.1), mean_grid = c(0, 0.05))
  fit <- spliv(model, d, method = "ltz", prior = list(mu = 0.05, Omega = 0.01))
  expect_equal(l$conf.high[l$x == 0.05 & l$delta == 0.1], fit$estimates$conf.high)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_silent(plot(s))
  expect_silent(plot(path))
  expect_error(spliv_sensitivity_surface(model, d), "needs `pattern`")
})

test_that("a BPE design equals the joint model", {
  d <- make_panel(units = 80, years = 10)
  d$inside <- d$unit > 40
  d$x <- d$x - 0.4 * d$z * d$inside
  by <- function(v) interaction(v, d$inside, drop = TRUE)
  joint <- transform(d, u = by(d$unit), t = by(d$year), z_out = z * !inside, w_in = w * inside, w_out = w * !inside)
  truth <- fixest::feols(y ~ z + w_in + w_out | u + t | x ~ z_out, joint, vcov = "hetero", notes = FALSE)
  design <- bpe_design("South", ~ inside, rationale = "Same direct effect in both areas.")
  fit <- spliv(model, d, fe = ~ unit + year, vcov = "hc1", method = "bpe", bpe_design = design)
  expect_equal(fit$estimates$estimate, coef(truth)[["fit_x"]], tolerance = 1e-8)
  expect_equal(fit$estimates$std.error, fixest::se(truth)[["fit_x"]], tolerance = 1e-8)

  first <- fixest::feols(x ~ z_out + I(z * inside) + w_in + w_out | u + t, joint, vcov = "hetero", notes = FALSE)
  expect_equal(fit$bpe$first_stage["outside", "estimate"], coef(first)[["z_out"]], tolerance = 1e-8)
  expect_equal(fit$bpe$first_stage["outside", "std.error"], fixest::se(first)[["z_out"]], tolerance = 1e-8)
  expect_output(print(fit), "Subset: South")
  no_controls <- spliv(y ~ x | z, d, fe = ~ unit, method = "bpe", bpe_design = design)
  truth <- fixest::feols(y ~ z | u | x ~ z_out, joint, notes = FALSE)
  expect_equal(no_controls$estimates$estimate, coef(truth)[["fit_x"]], tolerance = 1e-8)
  expect_error(spliv(model, d, method = "bpe"), "needs a `bpe_design`")
  expect_error(spliv(model, d, bpe_design = bpe_design("All", ~ unit > 0, "r")), "but not all of it")
})
