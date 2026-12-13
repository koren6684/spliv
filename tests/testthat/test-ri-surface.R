# ============================================================================
# Randomization inference and sensitivity surfaces
# ============================================================================

# ---- Simulated panel with year-level shocks ------------------------------------
make_ri_panel <- function(units = 60, years = 7, beta = 0.4, seed = 1) {
  set.seed(seed)
  d <- expand.grid(id = seq_len(units), year = 2000 + seq_len(years))
  shock <- rnorm(years)
  exposure <- 1 + 0.5 * rnorm(units)
  d$z <- shock[d$year - 2000] * exposure[d$id] + rnorm(nrow(d), sd = 0.3)
  d$u <- rnorm(nrow(d))
  d$x <- 0.7 * d$z + 0.5 * d$u + rnorm(nrow(d))
  d$y <- beta * d$x + d$u + rnorm(units)[d$id] + rnorm(nrow(d))
  d$dist <- runif(units, 0, 300)[d$id]
  d
}

ri_fixest_stat <- function(d, b0) {
  d$ys <- d$y - b0 * d$x
  m <- fixest::feols(ys ~ zp | id + year, d, cluster = ~ id, ssc = fixest::ssc(fixef.K = "none"))
  unname((coef(m)["zp"] / fixest::se(m)["zp"])^2)
}

# ---- Randomization inference ----------------------------------------------------
test_that("RI p-values match a direct permutation computation", {
  d <- make_ri_panel()
  ri <- spliv_ri(y ~ x | z, d, unit = ~ id, time = ~ year, fe = ~ id + year,
                 vcov = "cluster", cluster = ~ id, draws = 99, seed = 3, beta0 = 0.2)
  set.seed(3)
  perms <- t(replicate(99, sample.int(7)))
  zmat <- tapply(d$z, list(d$id, d$year), identity)
  d$zp <- d$z
  T0 <- ri_fixest_stat(d, 0.2)
  Tb <- apply(perms, 1, function(p) {
    d$zp <- zmat[cbind(d$id, p[d$year - 2000])]
    ri_fixest_stat(d, 0.2)
  })
  expect_equal(ri$observed_stat, T0, tolerance = 1e-8)
  expect_equal(ri$p_value, (1 + sum(Tb >= T0 - 1e-10)) / 100)
})

test_that("RI uses every permutation when there are few years", {
  d <- make_ri_panel(years = 4, seed = 2)
  ri <- spliv_ri(y ~ x | z, d, unit = ~ id, time = ~ year, fe = ~ id + year,
                 vcov = "hc1", draws = 999)
  expect_true(ri$exact)
  expect_equal(ri$draws, 24)
  expect_output(print(ri), "permutations, exact")
})

test_that("a direct-effect bound widens the RI set", {
  d <- make_ri_panel(seed = 4)
  args <- list(y ~ x | z, d, unit = ~ id, time = ~ year, fe = ~ id + year,
               vcov = "cluster", cluster = ~ id, draws = 99, seed = 5)
  r0 <- do.call(spliv_ri, args)
  r1 <- do.call(spliv_ri, c(args, list(delta = 0.2)))
  expect_lte(min(r1$ri_set$lower), min(r0$ri_set$lower))
  expect_gte(max(r1$ri_set$upper), max(r0$ri_set$upper))
  expect_gte(r1$p_value, r0$p_value)
})

test_that("RI drops observations whose shuffled year has no instrument", {
  d <- make_ri_panel(seed = 6)
  d <- d[!(d$id <= 5 & d$year <= 2002), ]
  ri <- spliv_ri(y ~ x | z, d, unit = ~ id, time = ~ year, fe = ~ id + year,
                 vcov = "hc1", draws = 49, seed = 1)
  expect_true(any(ri$share_kept < 1))
  expect_true(is.finite(ri$p_value))
})

test_that("RI rejects designs it does not cover", {
  d <- make_ri_panel(seed = 7)
  d$z2 <- rnorm(nrow(d))
  expect_error(spliv_ri(y ~ x | z + z2, d, unit = ~ id, time = ~ year, draws = 49),
               "one excluded instrument")
  d$s <- d$id <= 30
  design <- bpe_design(name = "Half", subset = ~ s, rationale = "r", transportability_rationale = "t")
  expect_error(spliv_ri(y ~ x | z, d, unit = ~ id, time = ~ year, draws = 49, bpe_design = design))
})

# ---- Sensitivity surfaces ----------------------------------------------------------
test_that("UCI surfaces agree with spliv() and with exact tipping points", {
  d <- make_ri_panel(seed = 8)
  decay <- function(h) spliv_pattern(~ exp(-dist / h), name = "Decay", rationale = "Fades with distance.")
  s <- spliv_sensitivity_surface(y ~ x | z, d, method = "uci", delta_grid = seq(0, 0.6, by = 0.1),
                                 pattern = decay, pattern_values = c(50, 150),
                                 fe = ~ id + year, vcov = "cluster", cluster = ~ id)
  expect_s3_class(s, "spliv_surface")
  fit <- spliv(y ~ x | z, d, fe = ~ id + year, method = "uci", delta = 0.3,
               violation_pattern = decay(150), vcov = "cluster", cluster = ~ id)
  row <- s[s$x == 150 & abs(s$y - 0.3) < 1e-12, ]
  expect_equal(row$conf.low, fit$estimates$conf.low[1], tolerance = 1e-8)
  expect_equal(row$conf.high, fit$estimates$conf.high[1], tolerance = 1e-8)

  path <- spliv_sensitivity_path(y ~ x | z, d, fe = ~ id + year, method = "uci",
                                 delta_grid = seq(0, 0.6, by = 0.1), violation_pattern = decay(150),
                                 vcov = "cluster", cluster = ~ id)
  expect_equal(attr(s, "frontier")$y[2], spliv_tipping_point(path)[["x"]], tolerance = 1e-8)
})

test_that("LTZ surfaces agree with spliv() and give the zero frontier", {
  d <- make_ri_panel(beta = 1, seed = 9)
  s <- spliv_sensitivity_surface(y ~ x | z, d, method = "ltz", delta_grid = seq(0, 0.6, by = 0.1),
                                 mean_grid = c(-0.2, 0, 0.2), fe = ~ id + year, vcov = "hc1")
  fit <- spliv(y ~ x | z, d, fe = ~ id + year, method = "ltz", delta = 0.4, vcov = "hc1")
  row <- s[s$x == 0 & abs(s$y - 0.4) < 1e-12, ]
  expect_equal(row$estimate, fit$estimates$estimate[1], tolerance = 1e-8)
  expect_equal(row$conf.low, fit$estimates$conf.low[1], tolerance = 1e-8)

  fr <- attr(s, "frontier")
  at <- fr$y[fr$x == 0]
  expect_gt(at, 0)
  fit_at <- spliv(y ~ x | z, d, fe = ~ id + year, method = "ltz", delta = at, vcov = "hc1")
  edge <- if (fit_at$estimates$estimate[1] > 0) fit_at$estimates$conf.low[1] else fit_at$estimates$conf.high[1]
  expect_equal(edge, 0, tolerance = 1e-8)
})

test_that("surface plots return ggplot objects or draw with base graphics", {
  d <- make_ri_panel(seed = 10)
  s <- spliv_sensitivity_surface(y ~ x | z, d, method = "ltz", delta_grid = seq(0, 0.4, by = 0.2),
                                 mean_grid = c(-0.1, 0.1), vcov = "hc1")
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    expect_s3_class(plot(s), "ggplot")
    expect_s3_class(plot(s, fill = "excludes_zero"), "ggplot")
  }
  expect_error(spliv_sensitivity_surface(y ~ x | z, d, method = "uci"), "need `pattern`")
  expect_error(spliv_sensitivity_surface(y ~ x | z, d, method = "ltz"), "need `mean_grid`")
})

# ---- Shuffling units within strata ---------------------------------------------
make_state_survey <- function(states = 24, per_state = 40, seed = 1) {
  set.seed(seed)
  st <- data.frame(state = seq_len(states), region = rep(1:4, length.out = states),
                   z = rnorm(states))
  st$z <- st$z + 0.5 * st$region
  d <- st[rep(seq_len(states), each = per_state), ]
  d$year <- rep(c(2004, 2008), length.out = nrow(d))
  d$u <- rnorm(nrow(d)) + rnorm(states)[d$state]
  d$x <- 0.6 * d$z + 0.5 * d$u + rnorm(nrow(d))
  d$y <- 0.3 * d$x + d$u + rnorm(nrow(d))
  d
}

test_that("shuffling units matches a direct permutation computation", {
  d <- make_state_survey()
  f <- y ~ x + factor(year) + factor(region) | z + factor(year) + factor(region)
  ri <- spliv_ri(f, d, unit = ~ state, scheme = "units", strata = ~ region,
                 vcov = "cluster", cluster = ~ state, draws = 99, seed = 4, beta0 = 0.1)

  # Same permutations, drawn within regions
  set.seed(4)
  groups <- split(seq_len(24), rep(1:4, length.out = 24))
  perms <- t(replicate(99, {
    p <- seq_len(24)
    for (g in groups) p[g] <- g[sample.int(length(g))]
    p
  }))
  z_state <- tapply(d$z, d$state, unique)
  stat <- function(zp) {
    d$zp <- zp
    d$ys <- d$y - 0.1 * d$x
    m <- fixest::feols(ys ~ zp + factor(year) + factor(region), d, cluster = ~ state)
    unname((coef(m)["zp"] / fixest::se(m)["zp"])^2)
  }
  T0 <- stat(d$z)
  Tb <- apply(perms, 1, function(p) stat(z_state[p][d$state]))
  expect_equal(ri$observed_stat, T0, tolerance = 1e-8)
  expect_equal(ri$p_value, (1 + sum(Tb >= T0 - 1e-10)) / 100)
  expect_output(print(ri), "within 4 strata of region")
})

test_that("unit permutations stay within strata and enumerate when few", {
  perms <- .ri_permutations(c(1, 1, 1, 2, 2, 2), draws = 999)
  expect_true(attr(perms, "exact"))
  expect_equal(nrow(perms), 36)
  expect_true(all(perms[, 1:3] <= 3) && all(perms[, 4:6] >= 4))
  expect_equal(nrow(unique(perms)), 36)

  set.seed(1)
  rand <- .ri_permutations(rep(1:3, each = 10), draws = 50)
  expect_false(attr(rand, "exact"))
  expect_true(all(apply(rand, 1, function(p) all(ceiling(p / 10) == rep(1:3, each = 10)))))
})

test_that("unit shuffling checks the instrument and strata", {
  d <- make_state_survey(seed = 2)
  d2 <- d
  d2$z[1] <- d2$z[1] + 1
  expect_error(spliv_ri(y ~ x | z, d2, unit = ~ state, scheme = "units", draws = 49),
               "varies within some unit-period cells")
  d3 <- d
  d3$region[1] <- d3$region[1] + 1
  expect_error(spliv_ri(y ~ x | z, d3, unit = ~ state, scheme = "units", strata = ~ region, draws = 49),
               "constant within each unit")
  expect_error(spliv_ri(y ~ x | z, d, unit = ~ state, scheme = "years", draws = 49), "needs `time`")
})
