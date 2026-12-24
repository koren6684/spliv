# Regression tests for the three defects fixed in spliv 0.3.1.

# 1. Transformed outcomes ------------------------------------------------------

test_that("a transformed outcome is fitted as written", {
  skip_if_not_installed("fixest")
  set.seed(1)
  n <- 500
  d <- data.frame(z = rnorm(n))
  d$x <- d$z + rnorm(n)
  d$y <- exp(0.5 * d$x + rnorm(n))

  fit <- spliv(log(y) ~ x | z, d, method = "ltz", delta = 0, vcov = "hc1")
  ref <- fixest::feols(log(y) ~ 1 | x ~ z, d, vcov = "hetero")
  expect_equal(fit$estimates$estimate[2], unname(coef(ref)["fit_x"]), tolerance = 1e-10)
  expect_equal(fit$estimates$std.error[2], unname(fixest::se(ref)["fit_x"]), tolerance = 1e-10)

  # I() and a function defined where the formula is written
  sq <- function(v) v^2
  fit_sq <- spliv(sq(x) ~ z | z, d, method = "ltz", delta = 0, vcov = "hc1")
  fit_I <- spliv(I(x^2) ~ z | z, d, method = "ltz", delta = 0, vcov = "hc1")
  expect_equal(fit_sq$estimates$estimate, fit_I$estimates$estimate, tolerance = 1e-12)
  d$x2 <- d$x^2
  fit_raw <- spliv(x2 ~ z | z, d, method = "ltz", delta = 0, vcov = "hc1")
  expect_equal(fit_I$estimates$estimate, fit_raw$estimates$estimate, tolerance = 1e-12)
})

test_that("rows with a non-finite transformed outcome are dropped with a message", {
  skip_if_not_installed("fixest")
  set.seed(1)
  n <- 300
  d <- data.frame(z = rnorm(n))
  d$x <- d$z + rnorm(n)
  d$y <- exp(0.5 * d$x + rnorm(n))
  d$y[1:2] <- 0
  d$y[3] <- NA

  expect_message(
    fit <- spliv(log(y) ~ x | z, d, method = "ltz", delta = 0, vcov = "hc1"),
    "2 observation\\(s\\) removed"
  )
  ref <- suppressMessages(fixest::feols(log(y) ~ 1 | x ~ z, d, vcov = "hetero"))
  expect_equal(fit$estimates$estimate[2], unname(coef(ref)["fit_x"]), tolerance = 1e-10)
  expect_equal(fit$estimates$std.error[2], unname(fixest::se(ref)["fit_x"]), tolerance = 1e-10)
})

# 2. Absorbed fixed effects in the small-sample corrections ---------------------

make_fe_panel <- function(seed = 2) {
  set.seed(seed)
  p <- expand.grid(id = 1:100, year = 1:4)
  p$state <- (p$id - 1) %/% 5 + 1
  p$z <- rnorm(400)
  p$w <- rnorm(400)
  p$x <- p$z + rnorm(100)[p$id] + rnorm(400)
  p$y <- 0.5 * p$x + 0.2 * p$w + rnorm(100)[p$id] + rnorm(400)
  p
}

test_that("iid, HC1 and cluster SEs count absorbed fixed effects as fixest does", {
  skip_if_not_installed("fixest")
  p <- make_fe_panel()
  unbalanced <- p[-sample(nrow(p), 70), ]
  for (d in list(p, unbalanced)) {
    for (fe in list(~ id + year, ~ id, ~ year)) {
      fx_fml <- stats::as.formula(paste("y ~ w |", paste(all.vars(fe), collapse = " + "), "| x ~ z"))
      for (v in c("iid", "hc1")) {
        fit <- spliv(y ~ x + w | z + w, d, fe = fe, method = "ltz", delta = 0, vcov = v)
        ref <- fixest::feols(fx_fml, d, vcov = if (v == "iid") "iid" else "hetero", fixef.rm = "none")
        expect_equal(fit$estimates$std.error[1], unname(fixest::se(ref)["fit_x"]), tolerance = 1e-10)
      }
      for (cl in list(~ id, ~ state, ~ year)) {
        fit <- spliv(y ~ x + w | z + w, d, fe = fe, method = "ltz", delta = 0,
                     vcov = "cluster", cluster = cl)
        ref <- fixest::feols(fx_fml, d, vcov = cl, fixef.rm = "none")
        expect_equal(fit$estimates$std.error[1], unname(fixest::se(ref)["fit_x"]), tolerance = 1e-10)
      }
    }
  }
})

test_that("the auditor's four-period example now matches fixest's defaults", {
  skip_if_not_installed("fixest")
  set.seed(2)
  p <- expand.grid(id = 1:100, year = 1:4)
  p$z <- rnorm(400)
  p$x <- p$z + rnorm(100)[p$id] + rnorm(400)
  p$y <- 0.5 * p$x + rnorm(100)[p$id] + rnorm(400)
  for (v in c("iid", "hc1")) {
    s <- spliv(y ~ x | z, p, fe = ~ id + year, method = "ltz", delta = 0, vcov = v)$estimates$std.error
    fx <- fixest::feols(y ~ 1 | id + year | x ~ z, p, vcov = if (v == "iid") "iid" else "hetero")
    expect_equal(s, unname(fixest::se(fx)["fit_x"]), tolerance = 1e-10)
  }
})

test_that("a fixed effect nested in the clusters is not counted, whatever else is absorbed", {
  p <- make_fe_panel()
  # state is collinear with the id effects, so both models are the same model
  a <- spliv(y ~ x + w | z + w, p, fe = ~ id + year, method = "ltz", delta = 0,
             vcov = "cluster", cluster = ~ state)
  b <- spliv(y ~ x + w | z + w, p, fe = ~ id + year + state, method = "ltz", delta = 0,
             vcov = "cluster", cluster = ~ state)
  expect_equal(a$estimates$std.error, b$estimates$std.error, tolerance = 1e-10)
  # every dimension nested in the clusters leaves one parameter, as in fixest
  fr <- data.frame(id = p$id, state = p$state)
  expect_equal(spliv:::.fe_df_count(fr, "cluster", p$state), 1)
  expect_equal(spliv:::.fe_df_count(fr, "hc1"), 100 + 20 - 1)
})

test_that("UCI, LTZ, paths, tipping points and surfaces share the corrected variance", {
  p <- make_fe_panel()
  fe <- ~ id + year
  ltz <- spliv(y ~ x + w | z + w, p, fe = fe, method = "ltz", delta = 0, vcov = "hc1")
  uci <- spliv(y ~ x + w | z + w, p, fe = fe, method = "uci", delta = 0, vcov = "hc1")
  expect_equal(uci$estimates$conf.low[1], ltz$estimates$conf.low[1], tolerance = 1e-10)
  expect_equal(uci$estimates$conf.high[1], ltz$estimates$conf.high[1], tolerance = 1e-10)

  path <- spliv_sensitivity_path(y ~ x + w | z + w, p, fe = fe, method = "uci",
                                 delta_grid = c(0, 0.05), vcov = "hc1")
  row0 <- path[path$term == "x" & path$delta == 0, ]
  expect_equal(row0$conf.low, uci$estimates$conf.low[1], tolerance = 1e-10)
  # the exact tipping point puts the interval's lower end at zero
  tp <- spliv_tipping_point(path)[["x"]]
  at_tp <- spliv(y ~ x + w | z + w, p, fe = fe, method = "uci", delta = tp, vcov = "hc1")
  expect_equal(at_tp$estimates$conf.low[1], 0, tolerance = 1e-6)
})

# 3. Conley: UCI and LTZ use the same repaired covariance ----------------------

make_conley_small <- function(seed = 1, n = 40) {
  set.seed(seed)
  d <- data.frame(lat = runif(n, 0, 2), lon = runif(n, 0, 2), w1 = rnorm(n), w2 = rnorm(n))
  d$z <- rnorm(n)
  d$x <- d$z + rnorm(n)
  d$y <- 0.5 * d$x + rnorm(n)
  d
}

# Union of 2SLS intervals refitted on y - gamma * z_scaled, each with the
# repaired Conley covariance of the refitted model.
brute_conley_uci <- function(f_adj, d, cv, delta, sd_z, term = "x", points = 401) {
  out <- c(Inf, -Inf)
  for (g in seq(-delta, delta, length.out = points)) {
    d$y_adj <- d$y - g * d$z / sd_z
    fit <- suppressWarnings(spliv(f_adj, d, vcov = cv, method = "ltz", delta = 0))
    row <- fit$estimates[fit$estimates$term == term, ]
    out <- c(min(out[1], row$conf.low), max(out[2], row$conf.high))
  }
  out
}

test_that("Conley UCI at delta = 0 equals LTZ at a zero prior, with a warning on repair", {
  d <- make_conley_small()
  cv <- spliv_conley(~ lat, ~ lon, cutoff = 120, kernel = "uniform")
  f <- y ~ x + w1 + w2 | z + w1 + w2
  expect_warning(uci <- spliv(f, d, vcov = cv), "not positive semidefinite")
  expect_warning(ltz <- spliv(f, d, vcov = cv, method = "ltz", delta = 0), "not positive semidefinite")
  expect_equal(uci$estimates$conf.low, ltz$estimates$conf.low, tolerance = 1e-10)
  expect_equal(uci$estimates$conf.high, ltz$estimates$conf.high, tolerance = 1e-10)
  expect_true(all(uci$estimates$conf.high > uci$estimates$conf.low))
  expect_true(any(grepl("not positive semidefinite", uci$warnings)))
})

test_that("repaired Conley UCI bounds equal a brute-force union of refitted models", {
  d <- make_conley_small()
  cv <- spliv_conley(~ lat, ~ lon, cutoff = 120, kernel = "uniform")
  f <- y ~ x + w1 + w2 | z + w1 + w2
  fit <- suppressWarnings(spliv(f, d, vcov = cv, delta = 0.2))
  sd_z <- 0.2 / fit$grid$gamma_max[1]
  brute <- brute_conley_uci(y_adj ~ x + w1 + w2 | z + w1 + w2, d, cv, delta = 0.2, sd_z = sd_z)
  row <- fit$estimates[fit$estimates$term == "x", ]
  expect_equal(c(row$conf.low, row$conf.high), brute, tolerance = 1e-4)

  path <- suppressWarnings(spliv_sensitivity_path(f, d, method = "uci", delta_grid = c(0, 0.2), vcov = cv))
  tp <- spliv_tipping_point(path)[["x"]]
  at_tp <- suppressWarnings(spliv(f, d, vcov = cv, delta = tp))
  expect_equal(at_tp$estimates$conf.low[2], 0, tolerance = 1e-6)
})

test_that("UCI and LTZ agree at delta = 0 across Conley designs, kernels and cutoffs", {
  for (seed in 1:30) {
    d <- make_conley_small(seed = seed, n = 60)
    for (kernel in c("uniform", "bartlett")) {
      cv <- spliv_conley(~ lat, ~ lon, cutoff = c(80, 150)[1 + seed %% 2], kernel = kernel)
      f <- y ~ x + w1 | z + w1
      uci <- suppressWarnings(spliv(f, d, vcov = cv))
      ltz <- suppressWarnings(spliv(f, d, vcov = cv, method = "ltz", delta = 0))
      expect_equal(uci$estimates$conf.low, ltz$estimates$conf.low, tolerance = 1e-9)
      expect_equal(uci$estimates$conf.high, ltz$estimates$conf.high, tolerance = 1e-9)
    }
  }
})

test_that("a positive semidefinite Conley covariance keeps the closed form and gives no warning", {
  d <- make_conley_small(n = 200)
  cv <- spliv_conley(~ lat, ~ lon, cutoff = 60, kernel = "bartlett")
  f <- y ~ x + w1 | z + w1
  expect_no_warning(fit <- spliv(f, d, vcov = cv, delta = 0.1))
  expect_false(any(grepl("positive semidefinite", fit$warnings)))
})
