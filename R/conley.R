#' Conley standard errors
#'
#' Allows the errors of nearby observations to be correlated: observations in
#' the same period that are less than `cutoff` kilometers apart (Conley 1999),
#' and, with `lag`, observations of the same unit up to `lag` periods apart
#' (Hsiang 2010). Pass the result to the `vcov` argument of [spliv()].
#'
#' @param lat,lon Coordinates, as column names or one-sided formulas. Decimal
#'   degrees, unless `distance = "euclidean"`.
#' @param cutoff Distance in kilometers beyond which errors are independent, or
#'   in the units of the coordinates if `distance = "euclidean"`.
#' @param kernel `"bartlett"` weights fall linearly to zero at the cutoff;
#'   `"uniform"` gives every pair within the cutoff the same weight.
#' @param unit,time The unit and period, as column names or one-sided formulas.
#'   Without `time`, the data are treated as one cross section.
#' @param lag Number of periods over which the errors of a unit are correlated,
#'   with weights that fall linearly. `Inf` gives all periods of a unit the same
#'   weight, as when errors are clustered by unit.
#' @param distance `"haversine"` or `"euclidean"`.
#'
#' @return An object of class `spliv_conley`.
#' @references
#' Conley, T. G. (1999). GMM estimation with cross sectional dependence.
#' *Journal of Econometrics*, 92(1), 1--45.
#'
#' Hsiang, S. M. (2010). Temperatures and cyclones strongly associated with
#' economic production in the Caribbean and Central America. *Proceedings of the
#' National Academy of Sciences*, 107(35), 15367--15372.
#' @export
#' @examples
#' spliv_conley(~ lat, ~ lon, cutoff = 500, unit = ~ cell, time = ~ year, lag = 2)
spliv_conley <- function(lat, lon, cutoff, kernel = c("bartlett", "uniform"),
                         unit = NULL, time = NULL, lag = 0,
                         distance = c("haversine", "euclidean")) {
  if (!is.numeric(cutoff) || length(cutoff) != 1L || !(cutoff > 0)) {
    stop("`cutoff` must be a positive number.")
  }
  if (lag > 0 && (is.null(unit) || is.null(time))) {
    stop("`lag` needs `unit` and `time`.")
  }
  structure(
    list(lat = column_name(lat), lon = column_name(lon), cutoff = cutoff, kernel = match.arg(kernel),
         unit = column_name(unit), time = column_name(time), lag = lag, distance = match.arg(distance)),
    class = "spliv_conley"
  )
}

#' @export
print.spliv_conley <- function(x, ...) {
  cat("Conley standard errors: ", x$kernel, " kernel, cutoff ", x$cutoff,
      if (x$distance == "haversine") " km", if (x$lag > 0) paste0(", ", x$lag, " lags"), "\n", sep = "")
  invisible(x)
}

# ~ lat or "lat"
column_name <- function(x) {
  if (inherits(x, "formula")) {
    x <- all.vars(x)
  }
  if (!is.null(x) && (!is.character(x) || length(x) != 1L)) {
    stop("Give each column as a name or a one-sided formula, such as ~ year.")
  }
  x
}

# Pairs of observations whose errors may be correlated, and their weights
conley_kernel <- function(spec, data) {
  place <- locations(data[[spec$lat]], data[[spec$lon]])
  pairs <- close_pairs(place$lat, place$lon, spec$cutoff, spec$distance)
  pairs <- pairs[pairs$km < spec$cutoff, ]
  period <- if (is.null(spec$time)) rep(1L, nrow(data)) else data[[spec$time]]
  kernel <- list(
    place = place$id, n_places = length(place$lat), i = pairs$i, j = pairs$j,
    weight = if (spec$kernel == "bartlett") 1 - pairs$km / spec$cutoff else rep(1, length(pairs$km)),
    periods = split(seq_len(nrow(data)), match(period, unique(period)))
  )
  if (spec$lag > 0) {
    kernel$serial <- serial_pairs(data[[spec$unit]], data[[spec$time]], spec$lag)
  }

  # The scores sum to zero, so a kernel that links nearly every pair of
  # observations would shrink the standard errors toward zero
  linked <- sum(kernel$serial$weight) + sum(vapply(kernel$periods, function(rows) {
    at <- tabulate(kernel$place[rows], kernel$n_places)
    sum(at * (at - 1)) / 2 + sum(kernel$weight * at[kernel$i] * at[kernel$j])
  }, 0))
  if (linked > 0.9 * choose(nrow(data), 2)) {
    stop("The Conley kernel links nearly all observations. Use a smaller `cutoff`, or give `time`.")
  }
  kernel
}

conley_meat <- function(S, kernel) {
  out <- matrix(0, ncol(S), ncol(S))
  for (rows in kernel$periods) {
    at <- matrix(0, kernel$n_places, ncol(S))
    sums <- rowsum(S[rows, , drop = FALSE], kernel$place[rows])
    at[as.integer(rownames(sums)), ] <- sums
    cross <- crossprod(kernel$weight * at[kernel$i, , drop = FALSE], at[kernel$j, , drop = FALSE])
    out <- out + crossprod(at) + cross + t(cross)
  }
  if (!is.null(kernel$serial)) {
    cross <- crossprod(kernel$serial$weight * S[kernel$serial$i, , drop = FALSE], S[kernel$serial$j, , drop = FALSE])
    out <- out + cross + t(cross)
  }
  out
}

# Distinct locations
locations <- function(lat, lon) {
  if (!is.numeric(lat) || !is.numeric(lon)) {
    stop("Coordinates must be numeric.")
  }
  key <- paste(signif(lat, 12), signif(lon, 12))
  first <- !duplicated(key)
  list(id = match(key, key[first]), lat = lat[first], lon = lon[first])
}

# Pairs i < j of locations up to `cutoff` apart, found in blocks by latitude
close_pairs <- function(lat, lon, cutoff, distance) {
  if (distance == "haversine" && any(abs(lat) > 90 | abs(lon) > 360)) {
    stop("Haversine distances need latitude and longitude in decimal degrees.")
  }
  radius <- 6371
  rad <- pi / 180
  band <- if (distance == "haversine") cutoff / (radius * rad) else cutoff
  order_lat <- order(lat)
  lat <- lat[order_lat]
  lon <- lon[order_lat]
  n <- length(lat)
  blocks <- lapply(split(seq_len(n), ceiling(seq_len(n) / 256)), function(a) {
    b <- a[1]:findInterval(lat[a[length(a)]] + band * (1 + 1e-9), lat)
    if (distance == "haversine") {
      h <- sin(outer(lat[a], lat[b], "-") * rad / 2)^2 +
        outer(cos(lat[a] * rad), cos(lat[b] * rad)) * sin(outer(lon[a], lon[b], "-") * rad / 2)^2
      km <- 2 * radius * asin(pmin(sqrt(h), 1))
    } else {
      km <- sqrt(outer(lat[a], lat[b], "-")^2 + outer(lon[a], lon[b], "-")^2)
    }
    near <- which(km <= cutoff & outer(a, b, "<"), arr.ind = TRUE)
    data.frame(i = order_lat[a[near[, 1]]], j = order_lat[b[near[, 2]]], km = km[near])
  })
  do.call(rbind, unname(blocks))
}

# Pairs of observations of the same unit up to `lag` periods apart
serial_pairs <- function(unit, time, lag) {
  if (!is.numeric(time) && !inherits(time, "Date")) {
    stop("`lag` needs a numeric or Date `time`.")
  }
  period <- match(time, sort(unique(time)))
  key <- paste(unit, period)
  if (anyDuplicated(key)) {
    stop("`lag` needs one observation per unit and period.")
  }
  do.call(rbind, lapply(seq_len(min(lag, max(period) - 1)), function(l) {
    later <- match(paste(unit, period + l), key)
    data.frame(i = which(!is.na(later)), j = later[!is.na(later)],
               weight = rep(1 - l / (lag + 1), sum(!is.na(later))))
  }))
}
