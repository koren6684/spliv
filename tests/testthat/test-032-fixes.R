# Regression tests for the audit defects fixed in spliv 0.3.2. Numbers in the
# comments refer to the defect list of the 0.3.0 validation report.

make_iv <- function(n = 400, seed = 3) {
  set.seed(seed)
  d <- data.frame(z = rnorm(n), w = rnorm(n))
  d$x <- d$z + 0.3 * d$w + rnorm(n)
  d$y <- 1 + 0.5 * d$x + 0.2 * d$w + rnorm(n)
  d
}

make_fe <- function(seed = 2) {
  set.seed(seed)
  p <- expand.grid(id = 1:60, year = 1:6)
  p$z <- rnorm(360)
  p$w <- rnorm(360)
  p$x <- 0.7 * p$z + 0.3 * p$w + rnorm(360)
  p$y <- 0.5 * p$x + 0.2 * p$w + rnorm(360)
  p
}

# 4. Conley kernel linking nearly every pair -----------------------------------
test_that("a Conley cutoff spanning the sample is an error", {
  set.seed(1)
  d <- make_iv(100)
  d$lat <- runif(100, 0, 1)
  d$lon <- runif(100, 0, 1)
  expect_error(spliv(y ~ x | z, d, vcov = spliv_conley(~ lat, ~ lon, cutoff = 5000)), "links")
  expect_silent(spliv(y ~ x | z, d, vcov = spliv_conley(~ lat, ~ lon, cutoff = 20)))
})

test_that("the Conley kernel defaults to Bartlett", {
  expect_identical(spliv_conley(~ lat, ~ lon, cutoff = 100)$kernel, "bartlett")
})

# 5. Path with its default method ------------------------------------------------
test_that("spliv_sensitivity_path() works with its default method", {
  d <- make_iv()
  p <- spliv_sensitivity_path(y ~ x | z, d, delta_grid = c(0, 0.1))
  expect_identical(attr(p, "method"), "uci")
})

# 6. Small-scale and absorbed regressors ---------------------------------------
test_that("units do not decide whether a regressor is kept", {
  p <- make_fe()
  base <- spliv(y ~ x + w | z + w, p, fe = ~ id + year, method = "ltz", delta = 0)
  p$w_small <- p$w * 1e-6
  p$x_small <- p$x * 1e-6
  small_w <- spliv(y ~ x + w_small | z + w_small, p, fe = ~ id + year, method = "ltz", delta = 0)
  small_x <- spliv(y ~ x_small + w | z + w, p, fe = ~ id + year, method = "ltz", delta = 0)
  expect_equal(small_w$estimates$estimate[1], base$estimates$estimate[1], tolerance = 1e-8)
  expect_equal(small_w$estimates$estimate[2], base$estimates$estimate[2] * 1e6, tolerance = 1e-6)
  expect_equal(small_x$estimates$estimate[1], base$estimates$estimate[1] * 1e6, tolerance = 1e-6)
})

test_that("absorbed treatments and instruments are errors; absorbed controls are dropped with a warning", {
  p <- make_fe()
  p$xbar <- ave(p$x, p$id)
  p$zbar <- ave(p$z, p$id)
  p$wbar <- ave(p$w, p$id)
  expect_error(spliv(y ~ xbar + w | z + w, p, fe = ~ id), "treatment `xbar` does not vary")
  expect_error(spliv(y ~ x | zbar, p, fe = ~ id), "instrument `zbar` does not vary")
  expect_warning(fit <- spliv(y ~ x + wbar | z + wbar, p, fe = ~ id, method = "ltz", delta = 0), "wbar")
  ref <- spliv(y ~ x | z, p, fe = ~ id, method = "ltz", delta = 0)
  expect_equal(fit$estimates, ref$estimates, tolerance = 1e-10)
})

# 7. lfe engine with integer or character ids ------------------------------------
test_that("the lfe engine accepts integer and character ids", {
  skip_if_not_installed("lfe")
  p <- make_fe()
  p$idc <- paste0("u", p$id)
  a <- spliv(y ~ x | z, p, fe = ~ id + year, fe_engine = "lfe", method = "ltz", delta = 0)
  b <- spliv(y ~ x | z, p, fe = ~ idc + year, fe_engine = "lfe", method = "ltz", delta = 0)
  ref <- spliv(y ~ x | z, p, fe = ~ id + year, method = "ltz", delta = 0)
  expect_equal(a$estimates, ref$estimates, tolerance = 1e-8)
  expect_equal(b$estimates, ref$estimates, tolerance = 1e-8)
})

# 8. Several excluded instruments ------------------------------------------------
test_that("delta relaxes every excluded instrument, whatever their order", {
  set.seed(4)
  n <- 300
  d <- data.frame(z1 = rnorm(n), z2 = rnorm(n))
  d$x <- d$z1 + d$z2 + rnorm(n)
  d$y <- 0.5 * d$x + rnorm(n)
  for (m in c("uci", "ltz")) {
    a <- spliv(y ~ x | z1 + z2, d, method = m, delta = 0.3, vcov = "hc1")
    b <- spliv(y ~ x | z2 + z1, d, method = m, delta = 0.3, vcov = "hc1")
    expect_equal(a$estimates$conf.low, b$estimates$conf.low, tolerance = 1e-10)
    expect_equal(a$estimates$conf.high, b$estimates$conf.high, tolerance = 1e-10)
  }
  a <- spliv(y ~ x | z1 + z2, d, delta = 0.3, vcov = "hc1")
  expect_setequal(a$grid$inst, c("z1", "z2"))
  only_z1 <- spliv(y ~ x | z1 + z2, d, delta = 0.3, vcov = "hc1", grid = list(inst = "z1"))
  expect_true(only_z1$estimates$conf.low[2] > a$estimates$conf.low[2])

  for (m in c("uci", "ltz")) {
    pa <- spliv_sensitivity_path(y ~ x | z1 + z2, d, method = m, delta_grid = c(0, 1), vcov = "hc1")
    pb <- spliv_sensitivity_path(y ~ x | z2 + z1, d, method = m, delta_grid = c(0, 1), vcov = "hc1")
    tp <- spliv_tipping_point(pa)[["x"]]
    expect_equal(tp, spliv_tipping_point(pb)[["x"]], tolerance = 1e-8)
    at_tp <- spliv(y ~ x | z1 + z2, d, method = m, delta = tp, vcov = "hc1")
    expect_equal(at_tp$estimates$conf.low[2], 0, tolerance = 1e-6)
  }
})

# 9. Grid steps ----------------------------------------------------------------
test_that("UCI bounds do not depend on grid$steps, and steps = 0 is an error", {
  d <- make_iv()
  ref <- spliv(y ~ x | z, d, delta = 0.3, vcov = "hc1")
  for (st in c(1, 2, 7)) {
    fit <- spliv(y ~ x | z, d, delta = 0.3, vcov = "hc1", grid = list(steps = st))
    expect_equal(fit$estimates, ref$estimates, tolerance = 1e-12)
  }
  expect_error(spliv(y ~ x | z, d, delta = 0.3, grid = list(steps = 0)), "steps")
  expect_error(spliv(y ~ x | z, d, delta = 0.3, grid = list(level = 1.5)), "level")
})

# 10, 11, 14, 19, 25. BPE ----------------------------------------------------------
make_bpe <- function(n = 800, seed = 21) {
  set.seed(seed)
  d <- data.frame(z = rnorm(n), w = rnorm(n))
  e <- rnorm(n)
  d$x <- ifelse(d$w > 0, 0.2, 1) * d$z + 0.5 * e + rnorm(n)
  d$y <- 0.7 * d$x + 0.25 * d$z + e
  d
}

test_that("BPE eligibility holds in paths, tipping points and surfaces", {
  set.seed(21)
  n <- 300
  d <- data.frame(z = rnorm(n), S = rep(c(TRUE, FALSE), each = n / 2))
  d$x <- ifelse(d$S, 0, 1) * d$z + rnorm(n)
  d$y <- 0.7 * d$x + rnorm(n)
  des <- bpe_design("S", ~ S, rationale = "Theory.")
  path <- spliv_sensitivity_path(y ~ x | z, d, method = "uci", bpe_design = des,
                                 delta_grid = c(0, 0.2), vcov = "hc1")
  expect_true(all(grepl("not applicable", path$error)))
  expect_true(is.na(spliv_tipping_point(path)[["x"]]))
  expect_error(
    spliv_sensitivity_surface(y ~ x | z, d, method = "ltz", bpe_design = des, delta_grid = c(0, 0.2),
                              mean_grid = 0, vcov = "hc1"),
    "not applicable"
  )
})

test_that("BPE subset formulas use the variables where they were written", {
  d <- make_bpe()
  fit_bpe <- function(dat) {
    cutoff <- 0
    des <- bpe_design("w above cutoff", ~ w > cutoff, rationale = "r", transportability_rationale = "t")
    spliv(y ~ x | z, dat, method = "bpe", bpe_design = des, vcov = "hc1")$bpe_diagnostics$n_S
  }
  expect_equal(fit_bpe(d), sum(d$w > 0))
  assign("cutoff", -0.5, envir = globalenv())
  on.exit(rm("cutoff", envir = globalenv()))
  expect_equal(fit_bpe(d), sum(d$w > 0))
})

test_that("a logical BPE subset lines up with the data when rows are dropped", {
  set.seed(21)
  n <- 600
  d <- data.frame(z = rnorm(n), S = rep(c(TRUE, FALSE), each = n / 2))
  d$x <- ifelse(d$S, 0, 1) * d$z + rnorm(n)
  d$y <- 0.7 * d$x + rnorm(n)
  d$y[1:4] <- NA
  a <- spliv(y ~ x | z, d, method = "bpe",
             bpe_design = bpe_design("S", d$S, rationale = "r", transportability_rationale = "t"))
  b <- spliv(y ~ x | z, d, method = "bpe",
             bpe_design = bpe_design("S", ~ S, rationale = "r", transportability_rationale = "t"))
  expect_equal(a$estimates, b$estimates, tolerance = 1e-12)
  expect_equal(a$bpe_diagnostics$n_S, sum(d$S & !is.na(d$y)))
})

test_that("rows with a missing subset value are dropped, not put in the comparison group", {
  d <- make_bpe()
  d$S <- d$w > 0
  d$S[1:5] <- NA
  des <- bpe_design("S", ~ S, rationale = "r", transportability_rationale = "t")
  expect_warning(fit <- spliv(y ~ x | z, d, method = "bpe", bpe_design = des, vcov = "hc1"), "dropped")
  ref <- spliv(y ~ x | z, d[-(1:5), ], method = "bpe", bpe_design = des, vcov = "hc1")
  expect_equal(fit$estimates, ref$estimates, tolerance = 1e-12)
  r <- fit$bpe_diagnostics$first_stage_ratio
  expect_true(r[["conf.low"]] < r[["estimate"]] && r[["estimate"]] < r[["conf.high"]])
})

test_that("equal first stages return the Anderson-Rubin set instead of an error", {
  set.seed(5)
  n <- 2000
  d <- data.frame(z = rnorm(n), S = rep(c(TRUE, FALSE), each = n / 2))
  d$x <- 0.5 * d$z + rnorm(n)
  # identical first stages in and out of the subset, to rounding
  d$x[!d$S] <- d$x[!d$S] - 0.5 * d$z[!d$S] + 0.5 * d$z[!d$S] * (1 + 1e-12)
  d$y <- 0.7 * d$x + rnorm(n)
  des <- bpe_design("S", ~ S, rationale = "r", transportability_rationale = "t")
  fit <- tryCatch(spliv(y ~ x | z, d, method = "bpe", bpe_design = des, vcov = "hc1"), error = function(e) e)
  expect_false(inherits(fit, "error"))
  ar <- fit$bpe_diagnostics$anderson_rubin
  expect_false(identical(ar$type, "bounded") && is.finite(ar$lower) && is.finite(ar$upper) &&
                 ar$upper - ar$lower < 1)
})

# 12. No intercept ----------------------------------------------------------------
test_that("y ~ x - 1 | z fits no intercept in either equation", {
  skip_if_not_installed("fixest")
  d <- make_iv()
  fit <- spliv(y ~ x - 1 | z, d, method = "ltz", delta = 0)
  ref <- fixest::feols(y ~ -1 | x ~ z, d)
  expect_equal(fit$estimates$estimate, unname(coef(ref)["fit_x"]), tolerance = 1e-10)
})

# 13, 23. One scale for priors and grid bounds ------------------------------------
test_that("explicit priors and grid bounds use the units of delta, with or without a pattern", {
  set.seed(3)
  n <- 500
  d <- data.frame(z = rnorm(n, sd = 10))
  d$x <- 0.05 * d$z + rnorm(n)
  d$y <- 0.5 * d$x + rnorm(n)
  unif <- spliv_pattern("uniform", ~ 1, rationale = "Same direct effect everywhere.")
  a <- spliv(y ~ x | z, d, method = "ltz", vcov = "hc1", prior = list(mu = 0.1, Omega = 0.05^2))
  b <- spliv(y ~ x | z, d, method = "ltz", vcov = "hc1", violation_pattern = unif,
             prior = list(mu = 0.1, Omega = 0.05^2))
  expect_equal(a$estimates$estimate[2], b$estimates$estimate[2], tolerance = 1e-10)
  expect_equal(a$estimates$std.error[2], b$estimates$std.error[2], tolerance = 1e-10)

  ua <- spliv(y ~ x | z, d, vcov = "hc1", grid = list(gmin = -0.1, gmax = 0.1))
  ub <- spliv(y ~ x | z, d, vcov = "hc1", violation_pattern = unif, grid = list(gmin = -0.1, gmax = 0.1))
  expect_equal(ua$estimates$conf.low[2], ub$estimates$conf.low[2], tolerance = 1e-10)
  expect_equal(ua$estimates, spliv(y ~ x | z, d, vcov = "hc1", delta = 0.1)$estimates, tolerance = 1e-10)

  expect_error(
    spliv(y ~ x | z, d, method = "ltz", prior = list(mu = c(0, 0.1), Omega = diag(c(0, 0.05^2)))),
    "covers only the excluded"
  )
})

# 15. Identification and fixed-effect syntax --------------------------------------
test_that("collinear controls are dropped, and unidentified models are errors", {
  skip_if_not_installed("fixest")
  d <- make_iv()
  d$w2 <- 2 * d$w
  expect_warning(fit <- spliv(y ~ x + w + w2 | z + w + w2, d, method = "ltz", delta = 0), "w2")
  expect_equal(fit$estimates$estimate[2], unname(coef(fixest::feols(y ~ w + w2 | x ~ z, d))["fit_x"]),
               tolerance = 1e-10)
  expect_error(spliv(y ~ x + w | w, d), "not identified")
  d$zc <- 3 * d$w
  expect_error(suppressWarnings(spliv(y ~ x + w | zc + w, d)), "not identified.*zc")
  d$x2 <- rnorm(nrow(d))
  expect_error(spliv(y ~ x + x2 + w | z + w, d), "not identified")
})

test_that("fe = ~ a^b is the interaction fixed effect", {
  skip_if_not_installed("fixest")
  p <- make_fe()
  p$grp <- p$id %% 7
  fit <- spliv(y ~ x + w | z + w, p, fe = ~ grp^year, vcov = "hc1", method = "ltz", delta = 0)
  ref <- fixest::feols(y ~ w | grp^year | x ~ z, p, vcov = "hetero", fixef.rm = "none")
  expect_equal(fit$estimates$estimate[1], unname(coef(ref)["fit_x"]), tolerance = 1e-10)
  expect_equal(fit$estimates$std.error[1], unname(fixest::se(ref)["fit_x"]), tolerance = 1e-10)
})

# 16. Cluster inputs ---------------------------------------------------------------
test_that("cluster vectors behave like cluster formulas", {
  d <- make_iv(300)
  d$cl <- rep(1:30, each = 10)
  d$cl[5] <- NA
  d$y[1:3] <- NA
  a <- spliv(y ~ x | z, d, vcov = "cluster", cluster = ~ cl, method = "ltz", delta = 0)
  b <- spliv(y ~ x | z, d, vcov = "cluster", cluster = d$cl, method = "ltz", delta = 0)
  expect_equal(a$estimates, b$estimates, tolerance = 1e-12)
  expect_warning(spliv(y ~ x | z, d, vcov = "hc1", cluster = ~ cl), "ignored")
  expect_error(spliv(y ~ x | z, d, vcov = "cluster", cluster = ~ cl + w), "one variable")
})

# 17. BPE with delta in print -------------------------------------------------------
test_that("print() shows the transport prior when method = 'bpe' has delta > 0", {
  d <- make_bpe()
  des <- bpe_design("w > 0", ~ w > 0, rationale = "r", transportability_rationale = "t")
  fit <- spliv(y ~ x | z, d, method = "bpe", bpe_design = des, delta = 0.3, vcov = "hc1")
  expect_output(print(fit), "transport assumption relaxed")
  expect_output(print(spliv(y ~ x | z, d, vcov = "hc1")), "observations: 800")
})

# 18, 20. spliv_ri() -----------------------------------------------------------------
test_that("spliv_ri() validates draws and theta_points", {
  set.seed(1)
  p <- expand.grid(id = 1:20, year = 1:6)
  p$z <- rnorm(120)
  p$x <- p$z + rnorm(120)
  p$y <- 0.5 * p$x + rnorm(120)
  expect_error(spliv_ri(y ~ x | z, p, unit = ~ id, time = ~ year, draws = 50.7), "whole number")
  expect_error(spliv_ri(y ~ x | z, p, unit = ~ id, time = ~ year, draws = 99, delta = 0.1, theta_points = 1), "theta_points")
  ri <- spliv_ri(y ~ x | z, p, unit = ~ id, time = ~ year, draws = 99, delta = 0.1, seed = 1)
  coarse <- spliv_ri(y ~ x | z, p, unit = ~ id, time = ~ year, draws = 99, delta = 0.1, seed = 1, theta_points = 3)
  expect_true(ri$p_value >= 0 && ri$p_value <= 1)
  expect_true(length(ri$theta_grid) > 21)
  expect_true(is.finite(coarse$p_value))
})

test_that("negative BPE thresholds are errors", {
  d <- make_bpe()
  des <- bpe_design("w > 0", ~ w > 0, rationale = "r", transportability_rationale = "t")
  expect_error(spliv(y ~ x | z, d, method = "bpe", bpe_design = des, bpe_min_n_S = -1), "non-negative")
})

# 21. Random state ---------------------------------------------------------------------
test_that("bpe_explore_subsets() restores the random-number state", {
  d <- make_bpe()
  d$S <- d$w > 0
  set.seed(9)
  before <- .Random.seed
  suppressWarnings(bpe_explore_subsets(d, y ~ x | z, rules = list(S = ~ S)))
  expect_identical(.Random.seed, before)
})

# 22. First-stage F -------------------------------------------------------------------
test_that("fits report the first-stage F and warn when it is weak", {
  skip_if_not_installed("fixest")
  d <- make_iv()
  fit <- spliv(y ~ x + w | z + w, d, vcov = "hc1")
  ref <- fixest::feols(x ~ z + w, d, vcov = "hetero")
  expect_equal(fit$first_stage$F, unname(fixest::tstat(ref)["z"])^2, tolerance = 1e-8)
  set.seed(1)
  d$zw <- rnorm(nrow(d))
  expect_warning(spliv(y ~ x | zw, d), "Weak first stage")
})

# 26. Paths compute the UCI terms once ------------------------------------------------
test_that("UCI paths match one fit per delta", {
  d <- make_iv()
  p <- spliv_sensitivity_path(y ~ x + w | z + w, d, method = "uci", delta_grid = c(0, 0.1, 0.3), vcov = "hc1")
  for (dl in c(0.1, 0.3)) {
    fit <- spliv(y ~ x + w | z + w, d, delta = dl, vcov = "hc1")
    row <- p[p$term == "x" & p$delta == dl, ]
    expect_equal(row$conf.low, fit$estimates$conf.low[2], tolerance = 1e-12)
    expect_equal(row$conf.high, fit$estimates$conf.high[2], tolerance = 1e-12)
  }
})
