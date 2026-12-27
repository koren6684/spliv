model <- y ~ x + w | z + w

test_that("Conley errors equal a sum over all pairs", {
  d <- make_panel(units = 25, years = 4)
  design <- spliv:::iv_design(model, d, vcov = spliv_conley(~ lat, ~ lon, 900, unit = ~ unit, time = ~ year, lag = 2))
  rad <- pi / 180
  weight <- outer(seq_len(100), seq_len(100), Vectorize(function(i, j) {
    if (d$unit[i] == d$unit[j]) {
      return(max(0, 1 - abs(d$year[i] - d$year[j]) / 3))
    }
    h <- sin((d$lat[i] - d$lat[j]) * rad / 2)^2 +
      cos(d$lat[i] * rad) * cos(d$lat[j] * rad) * sin((d$lon[i] - d$lon[j]) * rad / 2)^2
    (d$year[i] == d$year[j]) * max(0, 1 - 2 * 6371 * asin(sqrt(h)) / 900)
  }))
  score <- design$P[, 1] * design$resid
  fit <- spliv(model, d, vcov = spliv_conley(~ lat, ~ lon, 900, unit = ~ unit, time = ~ year, lag = 2))
  expect_equal(fit$estimates$std.error, sqrt(drop(score %*% weight %*% score)), tolerance = 1e-8)
  expect_error(spliv(model, d, vcov = spliv_conley(~ lat, ~ lon, 1e5, kernel = "uniform")), "nearly all")
  expect_output(print(spliv_conley("lat", "lon", 100)), "bartlett kernel")
})

test_that("randomization inference uses all reassignments when there are few", {
  d <- make_panel(units = 30, years = 4)
  ri <- spliv_ri(model, d, unit = ~ unit, time = ~ year, fe = ~ unit, draws = 99)
  expect_true(ri$exact)
  expect_equal(ri$draws, 24)

  # Statistics of all 24 orders of the years, by fixest
  orders <- spliv:::all_orders(1:4)
  z <- matrix(d$z, 4)
  stat <- apply(orders, 1, function(o) {
    d$shuffled <- as.vector(z[o, ])
    m <- fixest::feols(y ~ shuffled + w | unit, d, vcov = "hetero", notes = FALSE)
    fixest::tstat(m)[["shuffled"]]^2
  })
  expect_equal(ri$p_value, mean(stat >= stat[1] * (1 - 1e-10)))
})

test_that("randomization inference finds the effect and respects its options", {
  d <- make_panel(units = 40, years = 12)
  one <- spliv_ri(model, d, unit = ~ unit, time = ~ year, fe = ~ unit, draws = 99, seed = 3)
  expect_identical(one, spliv_ri(model, d, unit = ~ unit, time = ~ year, fe = ~ unit, draws = 99, seed = 3))
  expect_lt(one$p_value, 0.05)
  expect_true(one$ri_set$lower < 0.8 && one$ri_set$upper > 0.8)
  wide <- spliv_ri(model, d, unit = ~ unit, time = ~ year, fe = ~ unit, draws = 99, seed = 3, delta = 0.2)
  expect_true(wide$ri_set$lower < one$ri_set$lower && wide$ri_set$upper > one$ri_set$upper)
  gaps <- spliv_ri(model, d[-c(4, 90), ], unit = ~ unit, time = ~ year, fe = ~ unit, draws = 99, seed = 3)
  expect_lt(gaps$p_value, 0.05)
  units <- spliv_ri(model, d, unit = ~ unit, time = ~ year, scheme = "units", strata = ~ region, fe = ~ year, draws = 99, seed = 3)
  expect_equal(units$draws, 99)
  expect_error(spliv_ri(model, d, unit = ~ unit), "needs `time`")
  expect_error(spliv_ri(model, d, unit = ~ unit, time = ~ year, strata = ~ region), "constant")
  expect_output(print(one), "p-value for an effect of 0")
})

test_that("an infinite lag equals clustering by unit", {
  d <- make_panel()
  alone <- spliv_conley(~ lat, ~ lon, cutoff = 1e-6, unit = ~ unit, time = ~ year, lag = Inf)
  a <- spliv(y ~ x | z, d, fe = ~ unit + year, vcov = alone)$estimates$std.error
  b <- spliv(y ~ x | z, d, fe = ~ unit + year, vcov = "cluster", cluster = ~ unit)$estimates$std.error
  units <- length(unique(d$unit))
  df <- nrow(d) - 1 - length(unique(d$year))                   # unit effects are nested in the clusters
  expect_equal(a * sqrt(units / (units - 1) * (nrow(d) - 1) / df), b, tolerance = 1e-8)
})
