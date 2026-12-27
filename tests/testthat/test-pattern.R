model <- y ~ x + w | z + w

test_that("a pattern gives the union of refitted intervals", {
  d <- make_panel()
  z <- net_instrument(d)
  direct <- d$remote / mean(d$remote) * z / sd(z)
  both <- sapply(c(-0.2, 0.2), function(theta) refit(d, theta * direct))
  fit <- spliv(model, d, fe = ~ unit + year, vcov = "hc1", delta = 0.2, violation_pattern = spliv_pattern("Remote", ~ remote))
  expect_equal(interval(fit), c(min(both[1, ]), max(both[2, ])), tolerance = 1e-8)
})

test_that("the effective weight is the share of variation over the share of rows", {
  d <- make_panel()
  z <- net_instrument(d)
  zone <- d$unit > 45
  fit <- spliv(model, d, fe = ~ unit + year, violation_pattern = spliv_pattern("Zone", ~ unit > 45))
  expect_equal(fit$violation_pattern$effective_weight, sum(z[zone]^2) / sum(z^2) / mean(zone), tolerance = 1e-8)
})

test_that("patterns can be formulas, functions, names or vectors", {
  d <- make_panel()
  weight <- function(p) spliv(model, d, violation_pattern = spliv_pattern("p", p))$violation_pattern$effective_weight
  expect_equal(weight(~ remote), weight(function(data) data$remote))
  expect_equal(weight(~ remote), weight("remote"))
  expect_equal(weight(~ remote), weight(d$remote))
  expect_equal(weight(d$remote > 0.5), weight(~ remote > 0.5))
})

test_that("normalizations only change the units of delta", {
  d <- make_panel()
  tip <- function(normalize) {
    path <- spliv_sensitivity_path(model, d, delta_grid = 0, violation_pattern = spliv_pattern("p", ~ remote, normalize = normalize))
    spliv_tipping_point(path)[["x"]]
  }
  expect_equal(tip("max_abs") / tip("mean_abs"), max(d$remote) / mean(d$remote), tolerance = 1e-6)
  expect_equal(tip("none") / tip("mean_abs"), 1 / mean(d$remote), tolerance = 1e-6)
  expect_equal(tip("sd") / tip("none"), sd(d$remote), tolerance = 1e-6)
  even <- spliv(model, d, violation_pattern = spliv_pattern("p", ~ remote, normalize = "effective"))
  expect_equal(even$violation_pattern$effective_weight, 1)
})

test_that("with several instruments, the weight compares the largest shifts", {
  d <- make_panel()
  p <- spliv_pattern("Remote", ~ remote)
  wide <- function(method, pattern) {
    path <- spliv_sensitivity_path(y ~ x + w | z + z2 + w, d, method = method, delta_grid = 0, violation_pattern = pattern)
    c(spliv_tipping_point(path)[["x"]], path$effective_weight)
  }
  uniform <- wide("ltz", NULL)
  patterned <- wide("ltz", p)
  expect_equal(uniform[1] / patterned[1], patterned[2], tolerance = 1e-8)
})

test_that("patterns that cannot be used are reported", {
  d <- make_panel()
  use <- function(p, data = d) spliv(model, data, violation_pattern = p)
  expect_error(use(spliv_pattern("p", ~ unit > 100)), "zero throughout")
  expect_error(use(spliv_pattern("p", 1:3)), "one number per row")
  expect_error(use(spliv_pattern("p", ~ remote), transform(d, remote = ifelse(unit == 1, NA, remote))), "missing")
  expect_error(use("remote"), "must come from")
  expect_error(spliv_pattern("p", list()), "must be a one-sided formula")
})
