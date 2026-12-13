# ============================================================================
# Conley spatial and serial standard errors
# ============================================================================

# ---- Simulated panel on a map -----------------------------------------------
make_conley_panel <- function(n_loc = 80, n_t = 5, seed = 1) {
  set.seed(seed)
  loc <- data.frame(id = seq_len(n_loc), lat = runif(n_loc, 0, 6), lon = runif(n_loc, 30, 36))
  d <- merge(loc, data.frame(year = 2000 + seq_len(n_t)))
  n <- nrow(d)
  a_i <- rnorm(n_loc)[d$id]
  d$z <- rnorm(n) + 0.5 * cos(d$lat) + a_i
  d$u <- rnorm(n) + 0.5 * sin(d$lon) + 0.6 * a_i
  d$x <- 0.7 * d$z + 0.5 * d$u + rnorm(n)
  d$y <- d$x + d$u + rnorm(n)
  d$g <- (d$id - 1) %/% 4
  d[sample(n), ]
}

# Brute-force Conley SE of the slope in a just-identified IV with intercept
brute_conley_se <- function(d, cutoff, lag, kernel) {
  X <- cbind(1, d$x)
  Z <- cbind(1, d$z)
  b <- solve(crossprod(Z, X), crossprod(Z, d$y))
  u <- as.numeric(d$y - X %*% b)
  p <- d$lat * pi / 180
  l <- d$lon * pi / 180
  a <- sin(outer(p, p, "-") / 2)^2 + outer(cos(p), cos(p)) * sin(outer(l, l, "-") / 2)^2
  D <- 2 * 6371 * asin(pmin(sqrt(a), 1))
  K_sp <- if (kernel == "uniform") (D < cutoff) * 1 else pmax(0, 1 - D / cutoff) * (D < cutoff)
  K <- K_sp * outer(d$year, d$year, "==")
  gap <- abs(outer(d$year, d$year, "-"))
  K <- K + outer(d$id, d$id, "==") * (gap >= 1 & gap <= lag) * (1 - gap / (lag + 1))
  S <- Z * u
  B <- solve(crossprod(Z, X))
  V <- B %*% crossprod(S, K %*% S) %*% t(B)
  sqrt(V[2, 2])
}

ltz0_se <- function(fit) fit$estimates$std.error[fit$estimates$term == "x"]

# ---- Accuracy -----------------------------------------------------------------
test_that("Conley SEs match a brute-force computation in panels", {
  d <- make_conley_panel()
  for (cfg in list(list(300, 0, "uniform"), list(300, 2, "uniform"), list(500, 3, "bartlett"))) {
    cv <- spliv_conley(~ lat, ~ lon, cutoff = cfg[[1]], kernel = cfg[[3]],
                       unit = ~ id, time = ~ year, lag = cfg[[2]])
    fit <- spliv(y ~ x | z, d, vcov = cv, method = "ltz", delta = 0)
    expect_equal(ltz0_se(fit), brute_conley_se(d, cfg[[1]], cfg[[2]], cfg[[3]]), tolerance = 1e-8)
  }
})

test_that("Conley SEs in a cross section are close to fixest", {
  d <- make_conley_panel(n_loc = 200, n_t = 1, seed = 2)
  fit <- spliv(y ~ x | z, d, vcov = spliv_conley(~ lat, ~ lon, cutoff = 150), method = "ltz", delta = 0)
  ref <- fixest::feols(y ~ 1 | 0 | x ~ z, d,
                       vcov = fixest::vcov_conley(lat = "lat", lon = "lon", cutoff = 150, distance = "spherical"),
                       ssc = fixest::ssc(K.adj = FALSE))
  # fixest computes spherical distances its own way; agreement is close, not exact.
  expect_equal(ltz0_se(fit), unname(fixest::se(ref)["fit_x"]), tolerance = 0.02)
})

test_that("a zero cutoff with no serial term reproduces HC0", {
  d <- make_conley_panel(seed = 3)
  conley <- spliv(y ~ x | z, d, vcov = spliv_conley(~ lat, ~ lon, cutoff = 1e-6, time = ~ year),
                  method = "ltz", delta = 0)
  X <- cbind(1, d$x); Z <- cbind(1, d$z)
  b <- solve(crossprod(Z, X), crossprod(Z, d$y)); u <- as.numeric(d$y - X %*% b)
  B <- solve(crossprod(Z, X))
  hc0 <- sqrt((B %*% crossprod(Z * u) %*% t(B))[2, 2])
  expect_equal(ltz0_se(conley), hc0, tolerance = 1e-8)
})

# ---- Integration ----------------------------------------------------------------
test_that("Conley covariance flows through UCI, paths, fixed effects, and BPE", {
  d <- make_conley_panel(n_loc = 120, seed = 4)
  cv <- spliv_conley(~ lat, ~ lon, cutoff = 300, unit = ~ id, time = ~ year, lag = 1)

  u0 <- spliv(y ~ x | z, d, fe = ~ id + year, vcov = cv, method = "uci", delta = 0)
  l0 <- spliv(y ~ x | z, d, fe = ~ id + year, vcov = cv, method = "ltz", delta = 0)
  expect_equal(u0$estimates$conf.low[1], l0$estimates$conf.low[1], tolerance = 1e-8)

  path <- spliv_sensitivity_path(y ~ x | z, d, fe = ~ id + year, vcov = cv, method = "uci",
                                 delta_grid = seq(0, 0.3, by = 0.1))
  expect_s3_class(path, "spliv_sensitivity_path")
  expect_true(all(is.finite(as.data.frame(path)$conf.low)))

  d$s <- d$lat > 3
  design <- bpe_design(name = "North", subset = ~ s, rationale = "r", transportability_rationale = "t")
  bpe <- spliv(y ~ x | z, d, vcov = cv, method = "bpe", bpe_design = design, bpe_min_n_S = 50)
  expect_true(is.finite(bpe$estimates$std.error[1]))
  expect_true(is.na(bpe$bpe_diagnostics$clusters_S))
})

test_that("spliv_conley validates its inputs", {
  expect_error(spliv_conley(~ lat, ~ lon, cutoff = -1), "positive")
  expect_error(spliv_conley(~ lat, ~ lon, cutoff = 100, lag = 2), "requires `unit` and `time`")
  expect_output(print(spliv_conley("lat", "lon", 100, unit = "id", time = "year", lag = 1)), "Bartlett")
  d <- make_conley_panel(seed = 5)
  d$lat[1] <- 200
  expect_error(spliv(y ~ x | z, d, vcov = spliv_conley(~ lat, ~ lon, cutoff = 100)), "decimal degrees")
})
