model <- y ~ x + w | z + w

# Which units are within 500 km of each other, pair by pair
neighbors <- function(d) {
  rad <- pi / 180
  u <- d[!duplicated(d$unit), ]
  km <- function(i, j) {
    h <- sin((u$lat[i] - u$lat[j]) * rad / 2)^2 +
      cos(u$lat[i] * rad) * cos(u$lat[j] * rad) * sin((u$lon[i] - u$lon[j]) * rad / 2)^2
    2 * 6371 * asin(sqrt(h))
  }
  near <- 1 * (outer(seq_len(nrow(u)), seq_len(nrow(u)), km) <= 500)
  diag(near) <- 0
  dimnames(near) <- list(u$unit, u$unit)
  near
}

# Average of v over these units in the same year
average_nearby <- function(v, d, near) {
  vapply(seq_along(v), function(i) {
    others <- which(d$year == d$year[i] & near[as.character(d$unit[i]), as.character(d$unit)] == 1)
    if (length(others)) mean(v[others]) else 0
  }, 0)
}

test_that("the effective weight of a spillover is Moran's I", {
  d <- make_panel()[-c(5, 77), ]
  near <- neighbors(d)
  z <- net_instrument(d)
  nearby <- average_nearby(z, d, near)
  by_distance <- spliv_spillover(~ lat, ~ lon, cutoff = 500, time = ~ year)
  fit <- spliv(model, d, fe = ~ unit + year, vcov = "hc1", delta = 0.1, violation_pattern = by_distance)
  expect_equal(fit$violation_pattern$effective_weight, abs(sum(z * nearby) / sum(z^2)), tolerance = 1e-8)

  # The interval is the union of refitted intervals, and a matrix gives the same
  both <- sapply(c(-0.1, 0.1), function(theta) refit(d, theta * nearby / sd(z)))
  expect_equal(interval(fit), c(min(both[1, ]), max(both[2, ])), tolerance = 1e-8)
  by_matrix <- spliv_spillover(weights = near, unit = ~ unit, time = ~ year)
  expect_equal(spliv(model, d, fe = ~ unit + year, vcov = "hc1", delta = 0.1, violation_pattern = by_matrix)$estimates,
               fit$estimates)

  # Received in a zone: the average local Moran's I there
  zone <- d$unit > 30
  fit <- spliv(model, d, fe = ~ unit + year, violation_pattern =
                 spliv_spillover(~ lat, ~ lon, 500, ~ year, received = ~ unit > 30))
  expect_equal(fit$violation_pattern$effective_weight, abs(mean((z * nearby)[zone]) / mean(z^2)), tolerance = 1e-8)
})

test_that("sums and problems with spillovers", {
  d <- make_panel()
  ring <- matrix(0, 60, 60, dimnames = list(1:60, 1:60))
  ring[cbind(1:60, c(2:60, 1))] <- 2
  weight <- function(average) spliv(model, d, violation_pattern = spliv_spillover(
    weights = ring, unit = ~ unit, time = ~ year, average = average))$violation_pattern$effective_weight
  expect_equal(weight(FALSE), 2 * weight(TRUE))
  use <- function(...) spliv(model, d, violation_pattern = spliv_spillover(...))
  expect_error(use(~ lat, ~ lon, 500), "one observation per place and period")
  expect_error(use(~ lat, ~ lon, 1e-6, ~ year), "No place")
  expect_error(use(weights = ring[-1, -1], unit = ~ unit, time = ~ year), "row names")
  expect_error(spliv_spillover(~ lat, ~ lon), "Give either")
})
