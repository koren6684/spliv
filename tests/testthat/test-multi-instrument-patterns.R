# Patterned sensitivity with several excluded instruments. Each instrument gets
# a direct effect d_i * z_tilde_ik / sd_k with its own coefficient theta_k; the
# checks below rebuild that regressor by hand and compare spliv() with direct
# 2SLS fits. The pattern's regressor uses each instrument residualized on the
# controls, so it moves the coefficients of the controls differently from the
# uniform regressor (the raw instrument); the treatment coefficient is the same.

make_two_iv <- function(n = 600, seed = 11) {
  set.seed(seed)
  d <- data.frame(z1 = rnorm(n), z2 = rnorm(n, sd = 3), w = rnorm(n), exposure = runif(n))
  d$z2 <- d$z2 + 0.4 * d$w
  e <- rnorm(n)
  d$x <- 0.6 * d$z1 + 0.15 * d$z2 + 0.3 * d$w + 0.5 * e + rnorm(n)
  d$y <- 1 + 0.5 * d$x + 0.2 * d$w + 0.1 * d$exposure * d$z1 + e
  d
}

# Patterned direct-effect regressor built by hand (normalize = "mean_abs")
hand_pattern_G <- function(d, dvec, z = c("z1", "z2"), controls = "w") {
  dvec <- dvec / mean(abs(dvec))
  sapply(z, function(v) {
    zt <- stats::resid(stats::lm(stats::reformulate(controls, v), d))
    dvec * zt / stats::sd(zt)
  })
}

# Interval at one value of theta by direct 2SLS on y - G theta (HC1)
iv_at_theta <- function(d, G, theta, level = 0.95) {
  d$y_adj <- d$y - as.numeric(G %*% theta)
  m <- fixest::feols(y_adj ~ w | x ~ z1 + z2, d, vcov = "hetero")
  b <- stats::coef(m)[["fit_x"]]
  s <- fixest::se(m)[["fit_x"]]
  zc <- stats::qnorm(1 - (1 - level) / 2)
  c(est = b, lo = b - zc * s, hi = b + zc * s)
}

exposure <- spliv_pattern("exposure", ~ exposure, rationale = "Direct effect grows with exposure.")
uniform <- spliv_pattern("uniform", ~ 1, rationale = "Same direct effect everywhere.")

test_that("a pattern gives one direct-effect column per excluded instrument", {
  d <- make_two_iv()
  fit <- spliv(y ~ x + w | z1 + z2 + w, d, delta = 0.2, vcov = "hc1", violation_pattern = exposure)
  expect_setequal(fit$grid$inst, c("z1", "z2"))
  expect_equal(fit$violation_pattern$instrument, c("z1", "z2"))
  expect_named(fit$violation_pattern$effective_weight_by_instrument, c("z1", "z2"))
  expect_output(print(fit), "effective weight by instrument")
})

test_that("a uniform pattern reproduces uniform UCI and LTZ with two instruments", {
  d <- make_two_iv()
  for (m in c("uci", "ltz")) {
    a <- spliv(y ~ x + w | z1 + z2 + w, d, method = m, delta = 0.15, vcov = "hc1")
    b <- spliv(y ~ x + w | z1 + z2 + w, d, method = m, delta = 0.15, vcov = "hc1",
               violation_pattern = uniform)
    expect_equal(b$estimates$conf.low[2], a$estimates$conf.low[2], tolerance = 1e-8)
    expect_equal(b$estimates$conf.high[2], a$estimates$conf.high[2], tolerance = 1e-8)
  }
  a <- spliv(y ~ x + w | z1 + z2 + w, d, method = "ltz", vcov = "hc1",
             prior = list(mu = c(0.05, -0.02), Omega = diag(c(0.01, 0.04))))
  b <- spliv(y ~ x + w | z1 + z2 + w, d, method = "ltz", vcov = "hc1", violation_pattern = uniform,
             prior = list(mu = c(0.05, -0.02), Omega = diag(c(0.01, 0.04))))
  expect_equal(b$estimates$estimate[2], a$estimates$estimate[2], tolerance = 1e-8)
  expect_equal(b$estimates$std.error[2], a$estimates$std.error[2], tolerance = 1e-8)
})

test_that("patterned UCI with two instruments matches 2SLS over the box", {
  d <- make_two_iv()
  G <- hand_pattern_G(d, d$exposure)
  delta <- 0.2
  fit <- spliv(y ~ x + w | z1 + z2 + w, d, delta = delta, vcov = "hc1", violation_pattern = exposure)
  row <- fit$estimates[fit$estimates$term == "x", ]

  th <- seq(-delta, delta, length.out = 9)
  box <- expand.grid(t1 = th, t2 = th)
  brute <- t(apply(box, 1, function(t) iv_at_theta(d, G, t)))
  expect_equal(row$conf.low, min(brute[, "lo"]), tolerance = 1e-6)
  expect_equal(row$conf.high, max(brute[, "hi"]), tolerance = 1e-6)

  # One value per instrument: z2 held to the exclusion restriction
  fit1 <- spliv(y ~ x + w | z1 + z2 + w, d, delta = c(delta, 0), vcov = "hc1", violation_pattern = exposure)
  brute1 <- t(sapply(th, function(t) iv_at_theta(d, G, c(t, 0))))
  expect_equal(fit1$estimates$conf.low[fit1$estimates$term == "x"], min(brute1[, "lo"]), tolerance = 1e-6)

  # Asymmetric bounds
  fit2 <- spliv(y ~ x + w | z1 + z2 + w, d, vcov = "hc1", violation_pattern = exposure,
                grid = list(gmin = c(0, -0.1), gmax = c(0.3, 0)))
  corners <- expand.grid(t1 = c(0, 0.3), t2 = c(-0.1, 0))
  brute2 <- t(apply(corners, 1, function(t) iv_at_theta(d, G, t)))
  expect_equal(fit2$estimates$conf.low[fit2$estimates$term == "x"], min(brute2[, "lo"]), tolerance = 1e-6)
  expect_equal(fit2$estimates$conf.high[fit2$estimates$term == "x"], max(brute2[, "hi"]), tolerance = 1e-6)
})

test_that("patterned LTZ with two instruments matches beta_iv - A mu and V + A Omega A'", {
  d <- make_two_iv()
  G <- hand_pattern_G(d, d$exposure)
  base <- fixest::feols(y ~ w | x ~ z1 + z2, d, vcov = "hetero")
  A <- sapply(1:2, function(k) {
    d$g <- G[, k]
    stats::coef(fixest::feols(g ~ w | x ~ z1 + z2, d))[["fit_x"]]
  })
  mu <- c(0.1, -0.05)
  Om <- matrix(c(0.02, 0.005, 0.005, 0.01), 2)
  fit <- spliv(y ~ x + w | z1 + z2 + w, d, method = "ltz", vcov = "hc1", violation_pattern = exposure,
               prior = list(mu = mu, Omega = Om))
  row <- fit$estimates[fit$estimates$term == "x", ]
  expect_equal(row$estimate, stats::coef(base)[["fit_x"]] - sum(A * mu), tolerance = 1e-8)
  expect_equal(row$std.error, sqrt(fixest::se(base)[["fit_x"]]^2 + drop(t(A) %*% Om %*% A)), tolerance = 1e-8)

  # delta: independent zero-mean priors with SD delta on each coefficient
  fd <- spliv(y ~ x + w | z1 + z2 + w, d, method = "ltz", vcov = "hc1", violation_pattern = exposure, delta = 0.1)
  fp <- spliv(y ~ x + w | z1 + z2 + w, d, method = "ltz", vcov = "hc1", violation_pattern = exposure,
              prior = list(mu = 0, Omega = 0.1^2))
  expect_equal(fd$estimates, fp$estimates, tolerance = 1e-12)
  expect_error(
    spliv(y ~ x + w | z1 + z2 + w, d, method = "ltz", violation_pattern = exposure,
          prior = list(mu = c(0, 0, 0), Omega = 0.01)),
    "one value per excluded instrument"
  )
})

test_that("results do not depend on the order of the instruments", {
  d <- make_two_iv()
  for (m in c("uci", "ltz")) {
    a <- spliv(y ~ x + w | z1 + z2 + w, d, method = m, delta = 0.2, vcov = "hc1", violation_pattern = exposure)
    b <- spliv(y ~ x + w | z2 + z1 + w, d, method = m, delta = 0.2, vcov = "hc1", violation_pattern = exposure)
    expect_equal(a$estimates$conf.low, b$estimates$conf.low, tolerance = 1e-10)
    expect_equal(a$estimates$conf.high, b$estimates$conf.high, tolerance = 1e-10)
  }
})

test_that("with several instruments the effective weight compares shifts in the estimate", {
  d <- make_two_iv()
  # Shift in the estimate per unit of each theta, by 2SLS of the direct-effect
  # regressor itself on the treatment
  shifts <- function(dvec) {
    G <- hand_pattern_G(d, dvec)
    sapply(1:2, function(k) {
      d$g <- G[, k]
      stats::coef(fixest::feols(g ~ w | x ~ z1 + z2, d))[["fit_x"]]
    })
  }
  a_d <- shifts(d$exposure)
  a_1 <- shifts(rep(1, nrow(d)))
  uci <- spliv(y ~ x + w | z1 + z2 + w, d, method = "uci", delta = 0.1, vcov = "hc1", violation_pattern = exposure)
  ltz <- spliv(y ~ x + w | z1 + z2 + w, d, method = "ltz", delta = 0.1, vcov = "hc1", violation_pattern = exposure)
  expect_equal(uci$violation_pattern$effective_weight, sum(abs(a_d)) / sum(abs(a_1)), tolerance = 1e-8)
  expect_equal(ltz$violation_pattern$effective_weight, sqrt(sum(a_d^2) / sum(a_1^2)), tolerance = 1e-8)
  expect_equal(unname(uci$violation_pattern$effective_weight_by_instrument), a_d / a_1, tolerance = 1e-8)
})

test_that("the effective weight turns uniform tipping points into patterned ones with two instruments", {
  d <- make_two_iv()
  tip <- function(m, p, dat = d) spliv_tipping_point(spliv_sensitivity_path(
    y ~ x + w | z1 + z2 + w, dat, method = m, delta_grid = c(0, 1), vcov = "hc1", violation_pattern = p))[["x"]]
  w_of <- function(m, p, dat = d) spliv(y ~ x + w | z1 + z2 + w, dat, method = m, delta = 0.1, vcov = "hc1",
                                        violation_pattern = p)$violation_pattern$effective_weight
  # A pattern concentrated where the instruments vary most
  d$tail <- as.numeric(d$z1^2 + (d$z2 / 3)^2 > 3)
  tail_p <- spliv_pattern("tail", ~ tail, rationale = "Direct effect at extreme values.")
  expect_gt(w_of("uci", tail_p), 1.5)

  # LTZ: the prior adds delta^2 * sum(A_k^2) to the variance, so this is exact
  expect_equal(tip("ltz", tail_p) * w_of("ltz", tail_p), tip("ltz", uniform), tolerance = 1e-6)
  # UCI: exact up to the change in the standard error across theta
  expect_equal(tip("uci", tail_p) * w_of("uci", tail_p), tip("uci", uniform), tolerance = 0.05)

  # The rule holds when the instruments differ in strength and one first-stage
  # coefficient is negative, where a first-stage-variation weight does not
  set.seed(4)
  n <- 4000
  g <- data.frame(z1 = rnorm(n), w = rnorm(n), far = rbinom(n, 1, 0.3))
  g$z2 <- 0.6 * g$z1 + rnorm(n) * (1 + 2 * g$far)
  e <- rnorm(n)
  g$x <- 0.8 * g$z1 - 0.2 * g$z2 + 0.3 * g$w + 0.4 * e + rnorm(n)
  g$y <- 0.6 * g$x + e
  far <- spliv_pattern("far", ~ far, rationale = "Direct effect far away.")
  expect_equal(tip("uci", far, g) * w_of("uci", far, g), tip("uci", uniform, g), tolerance = 0.05)
})

test_that("normalize = 'effective' makes patterned and uniform results equivalent with two instruments", {
  d <- make_two_iv()
  eff <- spliv_pattern("exposure", ~ exposure, rationale = "x", normalize = "effective")
  for (m in c("uci", "ltz")) {
    fe <- spliv(y ~ x + w | z1 + z2 + w, d, method = m, delta = 0.1, vcov = "hc1", violation_pattern = eff)
    expect_equal(fe$violation_pattern$effective_weight, 1)
  }
  un <- spliv(y ~ x + w | z1 + z2 + w, d, method = "ltz", delta = 0.1, vcov = "hc1")
  expect_equal(fe$estimates$conf.low[fe$estimates$term == "x"],
               un$estimates$conf.low[un$estimates$term == "x"], tolerance = 1e-8)

  # An LTZ surface rescales the pattern as an LTZ fit does
  s <- spliv_sensitivity_surface(y ~ x + w | z1 + z2 + w, d, method = "ltz", delta_grid = 0.1, mean_grid = 0,
                                 vcov = "hc1", violation_pattern = eff)
  expect_equal(s$conf.low, fe$estimates$conf.low[fe$estimates$term == "x"], tolerance = 1e-8)
})

test_that("paths, tipping points and surfaces work with a pattern and two instruments", {
  d <- make_two_iv()
  for (m in c("uci", "ltz")) {
    p <- spliv_sensitivity_path(y ~ x + w | z1 + z2 + w, d, method = m, delta_grid = c(0, 0.5, 1),
                                vcov = "hc1", violation_pattern = exposure)
    tp <- spliv_tipping_point(p)[["x"]]
    expect_true(is.finite(tp) && tp > 0)
    at_tp <- spliv(y ~ x + w | z1 + z2 + w, d, method = m, delta = tp, vcov = "hc1", violation_pattern = exposure)
    expect_equal(at_tp$estimates$conf.low[at_tp$estimates$term == "x"], 0, tolerance = 1e-6)
  }

  fam <- function(a) spliv_pattern(paste("reach", a), function(dd) dd$exposure^a, rationale = "family")
  s <- spliv_sensitivity_surface(y ~ x + w | z1 + z2 + w, d, method = "uci", delta_grid = c(0.1, 0.3),
                                 pattern = fam, pattern_values = c(1, 2), vcov = "hc1")
  one <- spliv(y ~ x + w | z1 + z2 + w, d, delta = 0.3, vcov = "hc1", violation_pattern = fam(2))
  pick <- s$x == 2 & s$y == 0.3
  expect_equal(s$conf.low[pick], one$estimates$conf.low[one$estimates$term == "x"], tolerance = 1e-6)

  # LTZ surface without a pattern, now allowed with two instruments
  s2 <- spliv_sensitivity_surface(y ~ x + w | z1 + z2 + w, d, method = "ltz", delta_grid = c(0, 0.2),
                                  mean_grid = c(0, 0.1), vcov = "hc1")
  one2 <- spliv(y ~ x + w | z1 + z2 + w, d, method = "ltz", vcov = "hc1",
                prior = list(mu = 0.1, Omega = 0.2^2))
  pick2 <- s2$x == 0.1 & s2$y == 0.2
  expect_equal(s2$estimate[pick2], one2$estimates$estimate[one2$estimates$term == "x"], tolerance = 1e-8)
  expect_equal(s2$conf.low[pick2], one2$estimates$conf.low[one2$estimates$term == "x"], tolerance = 1e-8)
})

test_that("grid$inst cannot select some instruments when a pattern is used", {
  d <- make_two_iv()
  expect_error(
    spliv(y ~ x + w | z1 + z2 + w, d, delta = 0.2, violation_pattern = exposure, grid = list(inst = "z1")),
    "relaxes every excluded instrument"
  )
  ok <- spliv(y ~ x + w | z1 + z2 + w, d, delta = 0.2, violation_pattern = exposure,
              grid = list(inst = c("z2", "z1")))
  expect_s3_class(ok, "spliv_fit")
})

test_that("fixed effects: a uniform pattern matches uniform UCI with two instruments", {
  set.seed(5)
  p <- expand.grid(id = 1:80, year = 1:6)
  n <- nrow(p)
  p$z1 <- rnorm(n); p$z2 <- rnorm(n); p$w <- rnorm(n)
  p$x <- 0.5 * p$z1 + 0.4 * p$z2 + 0.3 * p$w + rnorm(n)
  p$y <- 0.5 * p$x + 0.2 * p$w + rnorm(n)
  for (m in c("uci", "ltz")) {
    a <- spliv(y ~ x + w | z1 + z2 + w, p, fe = ~ id + year, method = m, delta = 0.2,
               vcov = "cluster", cluster = ~ id)
    b <- spliv(y ~ x + w | z1 + z2 + w, p, fe = ~ id + year, method = m, delta = 0.2,
               vcov = "cluster", cluster = ~ id, violation_pattern = uniform)
    expect_equal(b$estimates$conf.low[1], a$estimates$conf.low[1], tolerance = 1e-8)
    expect_equal(b$estimates$conf.high[1], a$estimates$conf.high[1], tolerance = 1e-8)
  }
})
