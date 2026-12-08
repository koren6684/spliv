## Closed-form sensitivity engine, effective weights, pattern scalings, and
## exact tipping points (spliv 0.3.0).

# Reference implementations from spliv 0.2.1 ----------------------------------
# Refit the adjusted outcome at each grid point, with the cluster meat summed
# in a loop over clusters, exactly as 0.2.1 did.
reference_iv_vcov <- function(y, X, Z, vcov, cluster_id = NULL) {
  ZZinv <- solve(crossprod(Z))
  XZ <- crossprod(X, Z)
  bread <- solve(XZ %*% ZZinv %*% t(XZ))
  beta <- as.numeric(bread %*% XZ %*% ZZinv %*% crossprod(Z, y))
  u <- as.numeric(y - X %*% beta)
  n <- nrow(X); k <- ncol(X)
  if (vcov == "iid") {
    return(list(beta = beta, vcov = sum(u^2) / (n - k) * bread))
  }
  if (vcov == "hc1") {
    meat <- (n / (n - k)) * crossprod(Z * u)
  } else {
    cl <- as.factor(cluster_id)
    G <- nlevels(cl)
    meat <- matrix(0, ncol(Z), ncol(Z))
    for (g in levels(cl)) {
      idx <- which(cl == g)
      s <- crossprod(Z[idx, , drop = FALSE], u[idx])
      meat <- meat + s %*% t(s)
    }
    meat <- (G / (G - 1)) * ((n - 1) / (n - k)) * meat
  }
  H <- bread %*% XZ %*% ZZinv
  list(beta = beta, vcov = H %*% meat %*% t(H))
}

reference_uci <- function(y, X, Z, G, gamma_grid, vcov, cluster_id = NULL, level = 0.95) {
  zcrit <- stats::qnorm(1 - (1 - level) / 2)
  lo <- rep(Inf, ncol(X)); hi <- rep(-Inf, ncol(X))
  for (r in seq_len(nrow(gamma_grid))) {
    fit <- reference_iv_vcov(y - as.numeric(G %*% gamma_grid[r, ]), X, Z, vcov, cluster_id)
    se <- sqrt(diag(fit$vcov))
    lo <- pmin(lo, fit$beta - zcrit * se)
    hi <- pmax(hi, fit$beta + zcrit * se)
  }
  list(lo = lo, hi = hi)
}

make_overid_data <- function(n = 900, n_cl = 45, seed = 11) {
  set.seed(seed)
  cl <- rep(seq_len(n_cl), length.out = n)
  w <- rnorm(n)
  z1 <- 0.5 * w + rnorm(n)
  z2 <- rnorm(n) + rnorm(n_cl)[cl]
  x <- 0.6 * z1 + 0.4 * z2 + 0.3 * w + rnorm(n)
  y <- 0.8 * x + 0.1 * z1 + 0.2 * w + rnorm(n) + rnorm(n_cl, sd = 0.5)[cl]
  X <- cbind("(Intercept)" = 1, x = x, w = w)
  Z <- cbind("(Intercept)" = 1, z1 = z1, z2 = z2, w = w)
  list(y = y, X = X, Z = Z, cl = cl)
}

test_that("closed-form UCI matches refitting on every grid point", {
  dd <- make_overid_data()
  grids <- list(
    one = spliv:::.make_gamma_grid(-0.3, 0.3, 9),
    two = spliv:::.make_gamma_grid(c(-0.2, -0.1), c(0.2, 0.1), c(5, 4))
  )
  for (vc in c("iid", "hc1", "cluster")) {
    for (nm in names(grids)) {
      inst <- if (nm == "one") "z1" else c("z1", "z2")
      G <- dd$Z[, inst, drop = FALSE]
      ref <- reference_uci(dd$y, dd$X, dd$Z, G, grids[[nm]], vc, dd$cl)
      new <- spliv:::.sp_uci_mats(
        y = dd$y, X = dd$X, Z = dd$Z, inst_idx = match(inst, colnames(dd$Z)),
        gamma_grid = grids[[nm]], vcov = vc, cluster_id = if (vc == "cluster") dd$cl
      )
      expect_equal(new$conf.low, ref$lo, tolerance = 1e-10, info = paste(vc, nm))
      expect_equal(new$conf.high, ref$hi, tolerance = 1e-10, info = paste(vc, nm))
    }
  }
})

test_that("clustered variance from rowsum() matches the loop over clusters", {
  dd <- make_overid_data(seed = 12)
  ref <- reference_iv_vcov(dd$y, dd$X, dd$Z, "cluster", dd$cl)
  new <- spliv:::.iv_2sls_mats(dd$y, dd$X, dd$Z, vcov = "cluster", cluster_id = dd$cl)
  expect_equal(new$vcov, ref$vcov, tolerance = 1e-12, ignore_attr = TRUE)
})

test_that("UCI bounds over a box sit at its vertices", {
  dd <- make_overid_data(seed = 13)
  G <- dd$Z[, c("z1", "z2"), drop = FALSE]
  fine <- spliv:::.sp_uci_mats(dd$y, dd$X, dd$Z, inst_idx = 2:3,
    gamma_grid = spliv:::.make_gamma_grid(c(-0.2, -0.15), c(0.2, 0.15), c(31, 31)),
    vcov = "cluster", cluster_id = dd$cl)
  corners <- spliv:::.sp_uci_mats(dd$y, dd$X, dd$Z, inst_idx = 2:3,
    gamma_grid = spliv:::.make_gamma_grid(c(-0.2, -0.15), c(0.2, 0.15), c(2, 2)),
    vcov = "cluster", cluster_id = dd$cl)
  expect_equal(corners$conf.low, fine$conf.low, tolerance = 1e-12)
  expect_equal(corners$conf.high, fine$conf.high, tolerance = 1e-12)
})

test_that("exact tipping points bracket the zero crossing for UCI and LTZ", {
  d <- make_pattern_sensitivity_data(n = 4000, beta = 0.05, gamma = 0.6, seed = 777)
  d$cl_id <- rep(seq_len(80), length.out = nrow(d))
  p <- spliv_pattern("Exposure", ~ treatment_channel_exposure,
    rationale = "Direct effects follow exposure.")
  for (m in c("uci", "ltz")) {
    for (pat in list(NULL, p)) {
      path <- spliv_sensitivity_path(y ~ x + w | z + w, d, method = m,
        delta_grid = c(0, 0.1), vcov = "cluster", cluster = ~ cl_id,
        violation_pattern = pat)
      tip <- unname(spliv_tipping_point(path)["x"])
      expect_true(is.finite(tip) && tip > 0)
      below <- spliv(y ~ x + w | z + w, d, method = m, delta = tip * (1 - 1e-6),
        vcov = "cluster", cluster = ~ cl_id, violation_pattern = pat)
      above <- spliv(y ~ x + w | z + w, d, method = m, delta = tip * (1 + 1e-6),
        vcov = "cluster", cluster = ~ cl_id, violation_pattern = pat)
      row_b <- below$estimates[below$estimates$term == "x", ]
      row_a <- above$estimates[above$estimates$term == "x", ]
      expect_false(row_b$conf.low <= 0 && row_b$conf.high >= 0)
      expect_true(row_a$conf.low <= 0 && row_a$conf.high >= 0)
    }
  }
})

test_that("effective weight is the instrument-variation-weighted mean of the pattern", {
  d <- make_pattern_sensitivity_data(n = 3000, seed = 21)
  p <- spliv_pattern("Exposure", ~ treatment_channel_exposure,
    rationale = "Direct effects follow exposure.")
  fit <- spliv(y ~ x + w | z + w, d, method = "ltz", delta = 0.1, vcov = "hc1",
    violation_pattern = p)
  z_tilde <- stats::resid(stats::lm(z ~ w, data = d))
  dvec <- d$treatment_channel_exposure / mean(abs(d$treatment_channel_exposure))
  expect_equal(fit$violation_pattern$effective_weight,
    sum(z_tilde^2 * dvec) / sum(z_tilde^2), tolerance = 1e-10)

  # With one instrument, the LTZ shift per unit of delta scales by w.
  uni <- spliv(y ~ x + w | z + w, d, method = "ltz", delta = 0.1, vcov = "hc1",
    violation_pattern = spliv_pattern("Uniform", ~ 1, rationale = "Uniform."))
  expect_equal(fit$A["x", 1] / uni$A["x", 1], fit$violation_pattern$effective_weight,
    tolerance = 1e-10)
})

test_that("effective scaling matches the uniform analysis for the treatment", {
  d <- make_pattern_sensitivity_data(n = 3000, seed = 22)
  p_eff <- spliv_pattern("Exposure", ~ treatment_channel_exposure,
    rationale = "Direct effects follow exposure.", normalize = "effective")
  fit_eff <- spliv(y ~ x + w | z + w, d, method = "ltz", delta = 0.15, vcov = "hc1",
    violation_pattern = p_eff)
  fit_uni <- spliv(y ~ x + w | z + w, d, method = "ltz", delta = 0.15, vcov = "hc1")
  expect_equal(fit_eff$violation_pattern$effective_weight, 1)
  expect_equal(fit_eff$estimates$conf.low[2], fit_uni$estimates$conf.low[2], tolerance = 1e-10)
  expect_equal(fit_eff$estimates$conf.high[2], fit_uni$estimates$conf.high[2], tolerance = 1e-10)
  expect_error(spliv_eval_pattern(p_eff, d), "depends on the model's instrument")
})

test_that("mean_abs is the default scaling", {
  expect_identical(spliv_pattern("E", ~ e, rationale = "Illustration.")$normalize, "mean_abs")
})

test_that("mean_abs scaling divides by the mean absolute pattern value", {
  d <- data.frame(e = c(1, 2, 3, 6))
  p <- spliv_pattern("E", ~ e, rationale = "Illustration.", normalize = "mean_abs")
  expect_equal(as.numeric(spliv_eval_pattern(p, d)), d$e / mean(d$e))
})

test_that("patterned results do not depend on the instrument's location", {
  d <- make_pattern_sensitivity_data(n = 3000, seed = 23)
  d2 <- d
  d2$z <- d2$z + 50
  p <- spliv_pattern("Exposure", ~ treatment_channel_exposure,
    rationale = "Direct effects follow exposure.")
  f1 <- spliv(y ~ x + w | z + w, d, method = "uci", delta = 0.2, vcov = "hc1", violation_pattern = p)
  f2 <- spliv(y ~ x + w | z + w, d2, method = "uci", delta = 0.2, vcov = "hc1", violation_pattern = p)
  expect_equal(f1$estimates$conf.low[2], f2$estimates$conf.low[2], tolerance = 1e-8)
  expect_equal(f1$estimates$conf.high[2], f2$estimates$conf.high[2], tolerance = 1e-8)
})

test_that("a low effective weight under max_abs scaling is noted on the fit", {
  set.seed(24)
  d <- data.frame(z = rnorm(2000), w = rnorm(2000))
  d$x <- d$z + rnorm(2000)
  d$y <- 0.5 * d$x + rnorm(2000)
  d$skewed <- c(rep(0.01, 1990), rep(1, 10))
  p <- spliv_pattern("Skewed", ~ skewed, rationale = "Concentrated direct effect.",
    normalize = "max_abs")
  fit <- spliv(y ~ x + w | z + w, d, method = "uci", delta = 0.1, vcov = "hc1", violation_pattern = p)
  expect_lt(fit$violation_pattern$effective_weight, 0.2)
  expect_true(any(grepl("effective weight", fit$warnings)))
  expect_output(print(fit), "effective weight")
})

test_that("paths carry conf.low, effective_weight, and the residual outcome SD", {
  d <- make_pattern_sensitivity_data(n = 2000, seed = 25)
  path <- spliv_sensitivity_path(y ~ x + w | z + w, d, method = "uci",
    delta_grid = c(0, 0.1), vcov = "hc1")
  expect_true(all(c("conf.low", "conf.high", "effective_weight") %in% names(path)))
  expect_equal(path$conf.low, path$conf_low)
  expect_equal(unique(path$effective_weight), 1)
  expect_equal(attr(path, "residual_outcome_sd"),
    stats::sd(stats::resid(stats::lm(y ~ w, data = d))), tolerance = 1e-10)
})

test_that("legacy functions warn when called directly", {
  old <- options(spliv.silence_deprecation = FALSE)
  on.exit(options(old))
  set.seed(26)
  d <- data.frame(y = rnorm(60), x = rnorm(60), z = rnorm(60))
  expect_warning(sp_uci(y ~ x | z, d, inst = "z", gmin = -0.1, gmax = 0.1, grid = 3),
    "deprecated")
  expect_warning(sp_prior_ltz(y ~ x | z, d, inst_vary = "z", sd = 0.1), "deprecated")
  fit <- spliv(y ~ x | z, d, vcov = "hc1")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_no_warning(plot(fit))
})
