# ============================================================================
# Joint BPE: difference-in-first-stage IV with a transport assumption
# ============================================================================

# ---- Simulated data ---------------------------------------------------------
# A panel of units observed over periods. The first stage is pi_S inside the
# subset and pi_out outside it; the instrument's direct effect gamma is the
# same in both unless `transport_gap` is non-zero.
make_bpe_joint_data <- function(n_units = 300, n_t = 10, pi_S = 0, pi_out = 0.7,
                                beta = 1, gamma = 0.2, transport_gap = 0, seed = 1) {
  set.seed(seed)
  n <- n_units * n_t
  unit <- rep(seq_len(n_units), each = n_t)
  period <- rep(seq_len(n_t), times = n_units)
  s <- rep(rbinom(n_units, 1, 0.4), each = n_t) == 1
  a_unit <- rep(rnorm(n_units), each = n_t)
  a_t <- rep(rnorm(n_t), times = n_units)
  z <- rnorm(n) + 0.3 * a_unit
  w <- rnorm(n)
  u <- rnorm(n)
  x <- ifelse(s, pi_S, pi_out) * z + 0.4 * w + a_unit + 0.5 * u + rnorm(n)
  y <- beta * x + (gamma + transport_gap * !s) * z + 0.3 * w + a_unit + a_t + u + rnorm(n)
  data.frame(y, x, z, w, s, unit, period)
}

joint_design <- function() {
  bpe_design(
    name = "Inactive units",
    subset = ~ s,
    rationale = "The treatment channel is absent in these units.",
    transportability_rationale = "The instrument's direct effect is the same in all units."
  )
}

ar_t_stat <- function(d, b, rhs) {
  d$yb <- d$y - b * d$x
  m <- fixest::feols(stats::as.formula(paste("yb ~", rhs)), data = d, cluster = ~ unit,
                     ssc = fixest::ssc(adj = TRUE, cluster.adj = TRUE))
  unname(coef(m)["z_out"] / fixest::se(m)["z_out"])
}

# ---- Point estimates and standard errors ------------------------------------
test_that("joint BPE matches the difference-in-first-stage IV without fixed effects", {
  d <- make_bpe_joint_data(seed = 11)
  d$z_out <- d$z * !d$s
  d$s_num <- as.numeric(d$s)

  fit <- spliv(y ~ x + w | z + w, data = d, method = "bpe", bpe_design = joint_design(),
               vcov = "cluster", cluster = ~ unit)
  ref <- fixest::feols(y ~ z + s_num + w:s_num + w:I(1 - s_num) | 0 | x ~ z_out,
                       data = d, cluster = ~ unit)

  est <- fit$estimates[fit$estimates$term == "x", ]
  expect_equal(est$estimate, unname(coef(ref)["fit_x"]), tolerance = 1e-8)
  expect_equal(est$std.error, unname(fixest::se(ref)["fit_x"]), tolerance = 1e-6)
  expect_true(fit$bpe_diagnostics$eligibility_passed)
  expect_identical(fit$bpe_diagnostics$nuisance, "by_subset")
})

test_that("joint BPE matches fixest with subset-specific and shared fixed effects", {
  d <- make_bpe_joint_data(seed = 12)
  d$z_out <- d$z * !d$s

  by_subset <- spliv(y ~ x + w | z + w, data = d, fe = ~ unit + period, method = "bpe",
                     bpe_design = joint_design(), vcov = "cluster", cluster = ~ unit)
  # spliv does not count absorbed fixed effects in the small-sample correction.
  no_fe_k <- fixest::ssc(fixef.K = "none")
  ref_by <- fixest::feols(y ~ z + w:s | unit^s + period^s | x ~ z_out,
                          data = d, cluster = ~ unit, ssc = no_fe_k)
  expect_equal(by_subset$estimates$estimate[1], unname(coef(ref_by)["fit_x"]), tolerance = 1e-6)
  expect_equal(by_subset$estimates$std.error[1], unname(fixest::se(ref_by)["fit_x"]), tolerance = 1e-6)

  shared <- spliv(y ~ x + w | z + w, data = d, fe = ~ unit + period, method = "bpe",
                  bpe_design = joint_design(), bpe_nuisance = "shared",
                  vcov = "cluster", cluster = ~ unit)
  ref_sh <- fixest::feols(y ~ z + w | unit + period | x ~ z_out, data = d, cluster = ~ unit,
                          ssc = no_fe_k)
  expect_equal(shared$estimates$estimate[1], unname(coef(ref_sh)["fit_x"]), tolerance = 1e-6)
  expect_equal(shared$estimates$std.error[1], unname(fixest::se(ref_sh)["fit_x"]), tolerance = 1e-6)
})

test_that("joint BPE does not need a zero first stage in the subset", {
  d <- make_bpe_joint_data(n_units = 600, pi_S = 0.3, pi_out = 0.9, seed = 13)
  fit <- spliv(y ~ x + w | z + w, data = d, method = "bpe", bpe_design = joint_design(),
               vcov = "cluster", cluster = ~ unit)
  est <- fit$estimates[fit$estimates$term == "x", ]
  expect_lt(abs(est$estimate - 1), 4 * est$std.error)
  expect_gt(fit$bpe_diagnostics$first_stage_S[["estimate"]], 0.15)
})

# ---- Anderson-Rubin interval ------------------------------------------------
test_that("the Anderson-Rubin interval inverts the reduced-form test", {
  d <- make_bpe_joint_data(seed = 14)
  d$z_out <- d$z * !d$s
  rhs <- "z_out + z + s + w:s"
  val <- bpe_validate_design(y ~ x + w | z + w, data = d, design = joint_design(),
                             vcov = "cluster", cluster = ~ unit)
  ar <- val$anderson_rubin
  expect_identical(ar$type, "bounded")
  zc <- stats::qnorm(0.975)
  expect_equal(abs(ar_t_stat(d, ar$lower, rhs)), zc, tolerance = 1e-3)
  expect_equal(abs(ar_t_stat(d, ar$upper, rhs)), zc, tolerance = 1e-3)
  mid <- (ar$lower + ar$upper) / 2
  expect_lt(abs(ar_t_stat(d, mid, rhs)), zc)
})

test_that("a weak first-stage difference gives an unbounded AR interval, not an error", {
  d <- make_bpe_joint_data(pi_S = 0.7, pi_out = 0.7, seed = 15)
  fit <- spliv(y ~ x + w | z + w, data = d, method = "bpe", bpe_design = joint_design(),
               vcov = "cluster", cluster = ~ unit)
  ar <- fit$bpe_diagnostics$anderson_rubin
  expect_true(ar$type %in% c("two rays", "whole line"))
  expect_true(fit$bpe_diagnostics$eligibility_passed)
  expect_false(anyNA(fit$estimates$estimate))
  expect_match(paste(fit$warnings, collapse = " "), "differs little")
})

# ---- Transport sensitivity --------------------------------------------------
test_that("UCI and LTZ with a BPE design reduce to the BPE fit at delta = 0", {
  d <- make_bpe_joint_data(seed = 16)
  base <- spliv(y ~ x + w | z + w, data = d, method = "bpe", bpe_design = joint_design(),
                vcov = "cluster", cluster = ~ unit)
  u0 <- spliv(y ~ x + w | z + w, data = d, method = "uci", bpe_design = joint_design(),
              delta = 0, vcov = "cluster", cluster = ~ unit)
  l0 <- spliv(y ~ x + w | z + w, data = d, method = "ltz", bpe_design = joint_design(),
              delta = 0, vcov = "cluster", cluster = ~ unit)
  expect_equal(u0$estimates$conf.low[1], base$estimates$conf.low[1], tolerance = 1e-8)
  expect_equal(u0$estimates$conf.high[1], base$estimates$conf.high[1], tolerance = 1e-8)
  expect_equal(l0$estimates$estimate[1], base$estimates$estimate[1], tolerance = 1e-8)
  expect_equal(l0$estimates$std.error[1], base$estimates$std.error[1], tolerance = 1e-8)

  u1 <- spliv(y ~ x + w | z + w, data = d, method = "uci", bpe_design = joint_design(),
              delta = 0.1, vcov = "cluster", cluster = ~ unit)
  expect_lt(u1$estimates$conf.low[1], base$estimates$conf.low[1])
  expect_gt(u1$estimates$conf.high[1], base$estimates$conf.high[1])
})

test_that("a transport gap of theta is absorbed when the transport regressor is known", {
  d <- make_bpe_joint_data(n_units = 800, transport_gap = 0.15, seed = 17)
  biased <- spliv(y ~ x + w | z + w, data = d, method = "bpe", bpe_design = joint_design(),
                  vcov = "cluster", cluster = ~ unit)
  covered <- spliv(y ~ x + w | z + w, data = d, method = "uci", bpe_design = joint_design(),
                   delta = 0.3, vcov = "cluster", cluster = ~ unit)
  # A positive gap with a positive outside first stage biases beta upward.
  expect_gt(biased$estimates$estimate[1], 1)
  expect_lte(covered$estimates$conf.low[1], 1)
  expect_gte(covered$estimates$conf.high[1], 1)
})

test_that("BPE transport paths and exact tipping points agree with the grid", {
  d <- make_bpe_joint_data(seed = 18)
  path <- spliv_sensitivity_path(y ~ x + w | z + w, data = d, method = "uci",
                                 bpe_design = joint_design(), delta_grid = seq(0, 0.5, by = 0.025),
                                 vcov = "cluster", cluster = ~ unit)
  tp_exact <- spliv_tipping_point(path, type = "exact")
  tp_grid <- spliv_tipping_point(path, type = "grid")
  expect_true(is.finite(tp_exact[["x"]]))
  # The grid tipping point is the first grid value at or above the exact one.
  expect_gte(tp_grid[["x"]], tp_exact[["x"]] - 1e-8)
  expect_lt(tp_grid[["x"]] - tp_exact[["x"]], 0.025 + 1e-8)

  expect_error(
    spliv_sensitivity_path(y ~ x + w | z + w, data = d, method = "bpe",
                           bpe_design = joint_design(), delta = 0.5),
    "pass `bpe_design`"
  )
})

test_that("transport patterns are normalized among units outside the subset", {
  d <- make_bpe_joint_data(seed = 19)
  d$dist <- abs(rnorm(nrow(d))) + 1 + 5 * d$s
  pat <- spliv_pattern(~ dist, name = "Distance", rationale = "Farther units differ more.")
  fit <- spliv(y ~ x + w | z + w, data = d, method = "uci", bpe_design = joint_design(),
               violation_pattern = pat, delta = 0.1, vcov = "cluster", cluster = ~ unit)
  vp <- fit$violation_pattern
  expect_true(isTRUE(vp$transport))
  # The pattern is positive, so its mean outside the subset is its mean absolute value.
  expect_equal(vp$normalized_pattern_summary$mean, 1, tolerance = 1e-8)
  expect_equal(vp$normalized_pattern_summary$n, sum(!d$s))
  expect_match(paste(capture.output(print(fit)), collapse = "\n"), "transport violation")
})

test_that("joint BPE and its transport bounds do not depend on the instrument's units", {
  d <- make_bpe_joint_data(seed = 24)
  run_scaled <- function(multiplier) {
    scaled <- d
    scaled$z <- multiplier * scaled$z
    spliv(y ~ x + w | z + w, data = scaled, method = "uci", bpe_design = joint_design(),
          delta = 0.1, vcov = "cluster", cluster = ~ unit)
  }
  base <- run_scaled(1)
  for (m in c(0.01, 25)) {
    alt <- run_scaled(m)
    expect_equal(alt$estimates$conf.low[1], base$estimates$conf.low[1], tolerance = 1e-6)
    expect_equal(alt$estimates$conf.high[1], base$estimates$conf.high[1], tolerance = 1e-6)
    expect_equal(alt$bpe_diagnostics$first_stage_F, base$bpe_diagnostics$first_stage_F, tolerance = 1e-6)
  }
})

# ---- Eligibility and failure modes ------------------------------------------
test_that("BPE eligibility depends on design checks and sizes, not on F", {
  d <- make_bpe_joint_data(n_units = 40, n_t = 3, seed = 20)
  fit <- spliv(y ~ x + w | z + w, data = d, method = "bpe", bpe_design = joint_design(),
               vcov = "cluster", cluster = ~ unit)
  expect_true(all(is.na(fit$estimates$estimate)))
  expect_match(fit$errors, "BPE is not applicable")
  expect_error(
    spliv(y ~ x + w | z + w, data = d, method = "bpe", bpe_design = joint_design(),
          vcov = "cluster", cluster = ~ unit, bpe_not_applicable = "error"),
    "BPE is not applicable"
  )

  no_transport <- bpe_design(name = "No transport", subset = ~ s,
                             rationale = "The treatment channel is absent.")
  d2 <- make_bpe_joint_data(seed = 21)
  fit2 <- spliv(y ~ x + w | z + w, data = d2, method = "bpe", bpe_design = no_transport,
                vcov = "cluster", cluster = ~ unit)
  expect_false(fit2$bpe_diagnostics$eligibility_checks[["transportability_rationale"]])
  expect_true(all(is.na(fit2$estimates$estimate)))
})

test_that("bpe_validate_design returns the diagnostics that spliv stores", {
  d <- make_bpe_joint_data(seed = 22)
  fit <- spliv(y ~ x + w | z + w, data = d, method = "bpe", bpe_design = joint_design(),
               vcov = "cluster", cluster = ~ unit)
  val <- bpe_validate_design(y ~ x + w | z + w, data = d, design = joint_design(),
                             vcov = "cluster", cluster = ~ unit)
  expect_s3_class(val, "spliv_bpe_validation")
  expect_equal(val$first_stage_F, fit$bpe_diagnostics$first_stage_F)
  expect_equal(val$anderson_rubin$lower, fit$bpe_diagnostics$anderson_rubin$lower)
  expect_output(print(val), "Anderson-Rubin interval")
})

test_that("confirmatory BPE requires a valid, pre-specified design", {
  d <- make_bpe_joint_data(seed = 23)
  expect_error(spliv(y ~ x + w | z + w, data = d, method = "bpe"),
               "must be a `bpe_design\\(\\)` object")
  exploratory <- bpe_design(name = "Found later", subset = ~ s, rationale = "Seen in the data.",
                            pre_specified = FALSE)
  expect_error(spliv(y ~ x + w | z + w, data = d, method = "bpe", bpe_design = exploratory),
               "pre_specified = TRUE")
  no_rationale <- bpe_design(name = "No rationale", subset = ~ s, rationale = "")
  expect_error(spliv(y ~ x + w | z + w, data = d, method = "bpe", bpe_design = no_rationale),
               "non-empty `rationale`")
  d$x2 <- d$x + rnorm(nrow(d))
  d$z2 <- rnorm(nrow(d))
  expect_error(spliv(y ~ x + x2 + w | z + z2 + w, data = d, method = "bpe",
                     bpe_design = joint_design()),
               "one endogenous treatment")
})
