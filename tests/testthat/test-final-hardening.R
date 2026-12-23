test_that("baseline IV agrees with fixest across FE and covariance choices", {
  skip_if_not_installed("fixest")
  d <- make_synth_panel(n_gid = 30, n_t = 20, seed = 3101)
  f <- y ~ x + w1 + w2 | z + w1 + w2
  # fixest's default small-sample correction: absorbed fixed effects count,
  # except a dimension nested in the clusters.
  ssc <- fixest::ssc(
    K.adj = TRUE, K.fixef = "nonnested", G.adj = TRUE,
    G.df = "min", t.df = "min"
  )

  for (with_fe in c(FALSE, TRUE)) {
    for (vcov_i in c("iid", "hc1", "cluster")) {
      fe_i <- if (with_fe) ~ gid + ym else NULL
      cluster_i <- if (identical(vcov_i, "cluster")) ~ gid else NULL
      fit <- spliv(
        f, d, fe = fe_i, method = "uci", delta = 0,
        vcov = vcov_i, cluster = cluster_i
      )
      ref_vcov <- switch(vcov_i, iid = "iid", hc1 = "hetero", cluster = ~ gid)
      ref <- if (with_fe) {
        fixest::feols(
          y ~ w1 + w2 | gid + ym | x ~ z,
          data = d, vcov = ref_vcov, ssc = ssc
        )
      } else {
        fixest::feols(
          y ~ w1 + w2 | 0 | x ~ z,
          data = d, vcov = ref_vcov, ssc = ssc
        )
      }

      ref_names <- if (with_fe) c("fit_x", "w1", "w2") else c("(Intercept)", "fit_x", "w1", "w2")
      ref_idx <- match(ref_names, names(stats::coef(ref)))
      fit_estimate <- (fit$estimates$conf.low + fit$estimates$conf.high) / 2
      fit_se <- (fit$estimates$conf.high - fit$estimates$conf.low) /
        (2 * stats::qnorm(0.975))

      expect_equal(fit_estimate, unname(stats::coef(ref)[ref_idx]), tolerance = 1e-9)
      expect_equal(fit_se, unname(sqrt(diag(stats::vcov(ref)))[ref_idx]), tolerance = 1e-9)
    }
  }
})

test_that("manual adjusted-outcome refits reproduce point and bounded UCI intervals", {
  skip_if_not_installed("fixest")
  set.seed(3102)
  n <- 700
  z <- rnorm(n)
  w <- rnorm(n)
  x <- 0.8 * z + 0.3 * w + rnorm(n)
  y <- 1.1 * x + 0.25 * w + 0.12 * z + rnorm(n)
  d <- data.frame(y, x, z, w)
  theta <- 0.12
  theta_grid <- seq(-0.2, 0.2, length.out = 5)
  ssc <- fixest::ssc(K.adj = TRUE, K.fixef = "none")

  manual_interval <- function(theta_i) {
    d$adjusted_y <- d$y - theta_i * d$z
    ref <- fixest::feols(
      adjusted_y ~ w | 0 | x ~ z,
      data = d, vcov = "hetero", ssc = ssc
    )
    estimate <- unname(stats::coef(ref)[["fit_x"]])
    se <- unname(sqrt(diag(stats::vcov(ref)))[["fit_x"]])
    c(lower = estimate - stats::qnorm(0.975) * se,
      upper = estimate + stats::qnorm(0.975) * se)
  }

  point <- spliv(
    y ~ x + w | z + w, d, method = "uci", vcov = "hc1",
    scale_instrument = "none",
    grid = list(gmin = theta, gmax = theta, steps = 1)
  )
  point_ref <- manual_interval(theta)
  point_row <- point$estimates[point$estimates$term == "x", ]
  expect_equal(point_row$conf.low, unname(point_ref[["lower"]]), tolerance = 1e-9)
  expect_equal(point_row$conf.high, unname(point_ref[["upper"]]), tolerance = 1e-9)

  bounded <- spliv(
    y ~ x + w | z + w, d, method = "uci", vcov = "hc1",
    scale_instrument = "none",
    grid = list(gmin = min(theta_grid), gmax = max(theta_grid), steps = length(theta_grid))
  )
  manual_grid <- vapply(theta_grid, manual_interval, numeric(2))
  bounded_row <- bounded$estimates[bounded$estimates$term == "x", ]
  expect_equal(bounded_row$conf.low, min(manual_grid["lower", ]), tolerance = 1e-9)
  expect_equal(bounded_row$conf.high, max(manual_grid["upper", ]), tolerance = 1e-9)
})

test_that("missingness, cluster inputs, weak instruments, and singular designs are handled clearly", {
  d <- make_synth_panel(n_gid = 20, n_t = 15, seed = 3108)
  d$y[c(1, 7)] <- NA_real_
  d$w1[11] <- NA_real_
  d$gid[19] <- NA
  keep <- complete.cases(d[, c("y", "x", "z", "w1", "w2", "gid")])

  formula_cluster <- spliv(
    y ~ x + w1 + w2 | z + w1 + w2, d,
    method = "uci", delta = 0, vcov = "cluster", cluster = ~ gid
  )
  clean <- make_synth_panel(n_gid = 20, n_t = 15, seed = 3108)
  character_cluster <- spliv(
    y ~ x + w1 + w2 | z + w1 + w2, clean,
    method = "uci", delta = 0, vcov = "cluster",
    cluster = as.character(clean$gid)
  )
  clean_formula_cluster <- spliv(
    y ~ x + w1 + w2 | z + w1 + w2, clean,
    method = "uci", delta = 0, vcov = "cluster", cluster = ~ gid
  )
  expect_equal(length(formula_cluster$internals$y), sum(keep))
  expect_equal(clean_formula_cluster$estimates, character_cluster$estimates, tolerance = 1e-12)

  set.seed(3109)
  weak <- data.frame(z = rnorm(500))
  weak$x <- 1e-5 * weak$z + rnorm(500)
  weak$y <- weak$x + rnorm(500)
  weak_fit <- spliv(y ~ x | z, weak, method = "uci", delta = 0)
  expect_true(all(is.finite(weak_fit$estimates$conf.low)))

  singular <- data.frame(y = rnorm(100), x = rnorm(100), z = 1, w = rnorm(100))
  expect_error(
    spliv(y ~ x + w | z + w, singular, method = "uci", delta = 0),
    "(?i)singular|rank|variation|residualized instrument SD|not identified"
  )
  singular$w2 <- singular$w
  singular$z <- rnorm(100)
  # A collinear control is dropped with a warning, as fixest does
  expect_warning(
    dup <- spliv(y ~ x + w + w2 | z + w + w2, singular, method = "uci", delta = 0),
    "collinear"
  )
  one <- spliv(y ~ x + w | z + w, singular, method = "uci", delta = 0)
  expect_equal(dup$estimates, one$estimates, tolerance = 1e-10)
})

test_that("all plotting interfaces validate terms and return inputs invisibly", {
  d <- make_pattern_sensitivity_data(n = 300, seed = 3110)
  fit <- spliv(y ~ x + w | z + w, d, method = "uci", delta = 0)
  path <- spliv_sensitivity_path(
    y ~ x + w | z + w, d, method = "uci", delta_grid = c(0, 0.05)
  )
  low_level <- sp_sensitivity_uci_support(
    y ~ x + w | z + w, d, term = "x", inst_vary = "z",
    delta_grid = c(0, 0.05), grid = 3
  )

  plot_file <- tempfile(fileext = ".pdf")
  grDevices::pdf(plot_file)
  on.exit({
    if (grDevices::dev.cur() > 1) grDevices::dev.off()
    unlink(plot_file)
  }, add = TRUE)

  expect_identical(plot(fit), fit)
  expect_identical(plot(path, term = "x"), path)
  expect_identical(plot_sp_sensitivity(low_level), low_level)
  expect_error(plot(path, term = "absent"), "not found")
})
