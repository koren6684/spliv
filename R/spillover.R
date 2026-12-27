#' Spillovers of the instrument from nearby places
#'
#' Describes a violation of the exclusion restriction in which the instrument
#' affects the outcome in other places: a drought in one district, for example,
#' that leads to conflict in the next. Pass the result to the
#' `violation_pattern` argument of [spliv()], [spliv_sensitivity_path()] or
#' [spliv_ri()].
#'
#' For each observation, the function averages the instrument, net of controls
#' and fixed effects, over the places it is exposed to in the same period.
#' `delta` is then the direct effect of a one-standard-deviation change in the
#' instrument in all of these places. With one instrument and a spillover that
#' is received everywhere, the effective weight equals Moran's I of the
#' instrument. A spillover does not bias the estimate if the instrument varies
#' independently between places that affect each other.
#'
#' Which places affect each other should reflect the channel through which the
#' spillover operates. If theory gives no clear answer, report the results for
#' several distances.
#'
#' @param lat,lon Coordinates, as column names or one-sided formulas. Decimal
#'   degrees, unless `distance = "euclidean"`.
#' @param cutoff Places up to this distance from each other are exposed to each
#'   other, in kilometers, or in the units of the coordinates if
#'   `distance = "euclidean"`.
#' @param time The period, as a column name or one-sided formula. Leave it out
#'   for a single cross section.
#' @param weights Instead of a distance, a square matrix whose entry in row i
#'   and column j is the exposure of place i to place j. Its row names must match
#'   the values of `unit`.
#' @param unit The place, as a column name or one-sided formula. Needed with
#'   `weights`.
#' @param received Optional. A [spliv_pattern()], or a one-sided formula, that
#'   states where the spillover is received.
#' @param average Divide by the total exposure of each place? If `FALSE`, the
#'   direct effect grows with the number of exposed places.
#' @param name A short name.
#' @param distance `"haversine"` or `"euclidean"`.
#'
#' @return An object of class `spliv_spillover`.
#' @export
#' @examples
#' nearby <- spliv_spillover(~ lat, ~ lon, cutoff = 100, time = ~ year)
#' in_sahel <- spliv_spillover(~ lat, ~ lon, cutoff = 100, time = ~ year,
#'                             received = ~ region == "Sahel")
spliv_spillover <- function(lat = NULL, lon = NULL, cutoff = NULL, time = NULL,
                            weights = NULL, unit = NULL, received = NULL, average = TRUE,
                            name = "Spillover", distance = c("haversine", "euclidean")) {
  by_distance <- !is.null(lat) && !is.null(lon) && !is.null(cutoff)
  if (by_distance == !is.null(weights)) {
    stop("Give either `lat`, `lon` and `cutoff`, or `weights` and `unit`.")
  }
  if (!by_distance) {
    weights <- as.matrix(weights)
    if (is.null(unit) || nrow(weights) != ncol(weights) || is.null(rownames(weights))) {
      stop("`weights` must be a square matrix with row names that match the values of `unit`.")
    }
    diag(weights) <- 0
  }
  if (inherits(received, "formula")) {
    received <- spliv_pattern("received", received)
  }
  structure(
    list(name = name, lat = column_name(lat), lon = column_name(lon), cutoff = cutoff,
         time = column_name(time), weights = weights, unit = column_name(unit),
         received = received, average = average, distance = match.arg(distance)),
    class = "spliv_spillover"
  )
}

# Average of each column of Z over the places an observation is exposed to in the
# same period; zero without any
nearby_average <- function(spillover, data, Z) {
  needed <- unlist(spillover[c("lat", "lon", "time", "unit")])
  if (!all(needed %in% names(data)) || anyNA(data[needed])) {
    stop("The columns of the spillover must be in `data`, without missing values in the estimation sample.")
  }
  if (is.null(spillover$weights)) {
    place <- locations(data[[spillover$lat]], data[[spillover$lon]])
    pairs <- close_pairs(place$lat, place$lon, spillover$cutoff, spillover$distance)
    to <- c(pairs$i, pairs$j)
    from <- c(pairs$j, pairs$i)
    exposure <- rep(1, length(to))
    id <- place$id
  } else {
    linked <- which(spillover$weights != 0, arr.ind = TRUE)
    to <- linked[, 1]
    from <- linked[, 2]
    exposure <- spillover$weights[linked]
    id <- match(as.character(data[[spillover$unit]]), rownames(spillover$weights))
    if (anyNA(id)) {
      stop("Some values of `", spillover$unit, "` are not among the row names of `weights`.")
    }
  }
  period <- if (is.null(spillover$time)) rep(1L, nrow(data)) else match(data[[spillover$time]], unique(data[[spillover$time]]))

  # Row of the data for every place and period
  row_of <- matrix(NA_integer_, max(id, to, from), max(period))
  row_of[cbind(id, period)] <- seq_len(nrow(data))
  if (sum(!is.na(row_of)) < nrow(data)) {
    stop("Spillovers need one observation per place and period; is `time` missing?")
  }
  total <- matrix(0, nrow(data), ncol(Z), dimnames = dimnames(Z))
  exposed <- numeric(nrow(data))
  for (t in seq_len(ncol(row_of))) {
    receiver <- row_of[to, t]
    source <- row_of[from, t]
    both <- !is.na(receiver) & !is.na(source)
    if (any(both)) {
      sums <- rowsum(exposure[both] * cbind(1, Z[source[both], , drop = FALSE]), receiver[both])
      at <- as.integer(rownames(sums))
      exposed[at] <- sums[, 1]
      total[at, ] <- sums[, -1]
    }
  }
  if (!any(exposed != 0)) {
    stop("No place in the sample is exposed to another in the same period.")
  }
  if (spillover$average) total / ifelse(exposed == 0, 1, exposed) else total
}
