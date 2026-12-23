## ============================================================================
## Conley standard errors: spatial and serial dependence
##
## The covariance of a sum of scores s_i allows correlation between
##   (1) observations in the same period whose locations are closer than
##       `cutoff` km, with weight K(d) (uniform: 1; Bartlett: 1 - d / cutoff);
##   (2) observations of the same unit up to `lag` periods apart, with Bartlett
##       weight 1 - l / (lag + 1),
## following Conley (1999) and the panel version in Hsiang (2010). Pairs that
## differ in both unit and period are independent.
##
## Internally the prepared kernel travels in the `cluster_id` slot of the
## covariance code, and `.dep_cross()` replaces crossprod() for every score
## cross-product, so 2SLS, UCI, LTZ, BPE and randomization inference share it.
## ============================================================================


## ---- User-facing specification --------------------------------------------

#' Conley Spatial and Serial Covariance
#'
#' Specifies Conley standard errors for [spliv()],
#' [spliv_sensitivity_path()], [spliv_sensitivity_surface()], and
#' [spliv_ri()]. Scores are allowed to be correlated across observations in
#' the same period that lie within `cutoff` kilometers of each other and,
#' when `lag > 0`, within the same unit across up to `lag` periods.
#'
#' @param lat,lon Latitude and longitude in decimal degrees, as one-sided
#'   formulas (`~ lat`) or column names. With `distance = "euclidean"`, these
#'   are projected coordinates (northing and easting) in kilometers.
#' @param cutoff Distance cutoff in kilometers.
#' @param kernel Spatial kernel: `"bartlett"` (default; weight `1 - d / cutoff`)
#'   or `"uniform"` (weight 1 within the cutoff). The uniform kernel more often
#'   gives a covariance matrix that is not positive semidefinite, which spliv
#'   then repairs. The default was `"uniform"` before spliv 0.3.2.
#' @param unit,time Unit and period identifiers, as one-sided formulas or
#'   column names. `time` defines the periods within which spatial
#'   correlation is allowed; without it, the data are treated as one cross
#'   section. `time` must be numeric (for example a year) or a `Date` when
#'   `lag > 0`.
#' @param lag Number of periods of serial correlation within a unit, with
#'   Bartlett weights. `0` allows none.
#' @param distance `"haversine"` (great-circle distance on a sphere of radius
#'   6371 km) or `"euclidean"`.
#'
#' @details No small-sample correction is applied. A Conley covariance matrix
#'   need not be positive semidefinite in finite samples, especially with the
#'   uniform kernel. When the coefficient covariance is not, its negative
#'   eigenvalues are set to zero and [spliv()] warns. UCI bounds use the same
#'   repair at every value of the direct effect, so UCI at `delta = 0` equals
#'   LTZ at a zero prior; when the joint score covariance is not positive
#'   semidefinite, the bounds are found on a dense grid rather than at the
#'   corners of the violation range.
#'
#' @return An object of class `spliv_conley`, passed as `vcov`.
#'
#' @references Conley, T. G. (1999). GMM estimation with cross sectional
#'   dependence. *Journal of Econometrics*, 92(1), 1-45.
#'
#'   Hsiang, S. M. (2010). Temperatures and cyclones strongly associated with
#'   economic production in the Caribbean and Central America. *Proceedings of
#'   the National Academy of Sciences*, 107(35), 15367-15372.
#'
#' @examples
#' cv <- spliv_conley(~ lat, ~ lon, cutoff = 500, unit = ~ id, time = ~ year, lag = 2)
#' cv
#' @export
spliv_conley <- function(lat, lon, cutoff,
                         kernel = c("bartlett", "uniform"),
                         unit = NULL, time = NULL, lag = 0,
                         distance = c("haversine", "euclidean")) {
  kernel <- match.arg(kernel)
  distance <- match.arg(distance)
  if (!is.numeric(cutoff) || length(cutoff) != 1L || !is.finite(cutoff) || cutoff <= 0) {
    stop("`cutoff` must be a positive number of kilometers.")
  }
  if (!is.numeric(lag) || length(lag) != 1L || !is.finite(lag) || lag < 0 || lag != round(lag)) {
    stop("`lag` must be a non-negative integer.")
  }
  if (lag > 0 && (is.null(unit) || is.null(time))) {
    stop("Serial correlation (`lag > 0`) requires `unit` and `time`.")
  }
  vars <- list(lat = lat, lon = lon, unit = unit, time = time)
  vars <- lapply(vars, .conley_var_name)
  structure(
    list(
      lat = vars$lat, lon = vars$lon, unit = vars$unit, time = vars$time,
      cutoff = as.numeric(cutoff), kernel = kernel, lag = as.integer(lag),
      distance = distance
    ),
    class = "spliv_conley"
  )
}

#' @export
print.spliv_conley <- function(x, ...) {
  cat("Conley covariance:", x$kernel, "kernel,", x$cutoff, "km cutoff,", x$distance, "distance\n")
  cat("  coordinates:", x$lat, "/", x$lon,
      if (!is.null(x$time)) paste0("; periods: ", x$time) else "; one cross section", "\n")
  if (x$lag > 0) {
    cat("  serial correlation within", x$unit, "up to", x$lag, "periods (Bartlett)\n")
  }
  invisible(x)
}

# Accept `~ var` or "var"; return the column name or NULL
.conley_var_name <- function(v) {
  if (is.null(v)) {
    return(NULL)
  }
  if (inherits(v, "formula")) {
    nm <- all.vars(v)
    if (length(nm) != 1L) {
      stop("Each Conley variable must be a single column, e.g. ~ lat.")
    }
    return(nm)
  }
  if (is.character(v) && length(v) == 1L) {
    return(v)
  }
  stop("Conley variables must be one-sided formulas or column names.")
}

.conley_vars <- function(spec) {
  unique(c(spec$lat, spec$lon, spec$unit, spec$time))
}

# Normalize a user `vcov` argument to a type string plus an optional spec
.normalize_vcov <- function(vcov, allowed = c("iid", "hc1", "cluster")) {
  if (inherits(vcov, "spliv_conley")) {
    return(list(type = "conley", conley = vcov))
  }
  if (!is.character(vcov)) {
    stop("`vcov` must be one of ", paste0('"', allowed, '"', collapse = ", "),
         " or a `spliv_conley()` specification.")
  }
  list(type = match.arg(tolower(vcov[1]), allowed), conley = NULL)
}


## ---- Prepared kernel ---------------------------------------------------------

# Build the location pairs and serial pairs for the estimation sample
.conley_kernel <- function(spec, data_cc) {
  missing_vars <- setdiff(.conley_vars(spec), names(data_cc))
  if (length(missing_vars)) {
    stop("Conley variable(s) not found in `data`: ", paste(missing_vars, collapse = ", "))
  }
  n <- nrow(data_cc)
  lat <- as.numeric(data_cc[[spec$lat]])
  lon <- as.numeric(data_cc[[spec$lon]])
  if (anyNA(lat) || anyNA(lon)) {
    stop("Conley coordinates contain missing values in the estimation sample.")
  }
  if (identical(spec$distance, "haversine") &&
      (any(abs(lat) > 90) || any(abs(lon) > 360))) {
    stop("Haversine distance needs latitude and longitude in decimal degrees.")
  }

  # Locations: unique coordinate pairs
  key <- paste(signif(lat, 12), signif(lon, 12))
  loc <- match(key, unique(key))
  first <- !duplicated(loc)
  loc_lat <- lat[first][order(loc[first])]
  loc_lon <- lon[first][order(loc[first])]
  pairs <- .conley_location_pairs(loc_lat, loc_lon, spec$cutoff, spec$distance, spec$kernel)

  # Periods for the spatial part
  period <- if (is.null(spec$time)) rep(1L, n) else match(data_cc[[spec$time]], unique(data_cc[[spec$time]]))
  if (anyNA(period)) {
    stop("The Conley time variable contains missing values in the estimation sample.")
  }

  # Serial pairs within unit
  serial <- NULL
  if (spec$lag > 0) {
    serial <- .conley_serial_pairs(data_cc[[spec$unit]], data_cc[[spec$time]], spec$lag)
  }

  kernel <- structure(
    list(
      n = n,
      loc = loc,
      n_loc = length(loc_lat),
      period_rows = split(seq_len(n), period),
      pairs = pairs,
      serial = serial,
      spec = spec
    ),
    class = "spliv_conley_kernel"
  )
  # When the kernel links nearly every pair of observations, the scores sum to
  # about zero over the linked pairs and the standard errors collapse toward
  # zero, as with a single cluster.
  share <- .conley_link_share(kernel)
  if (is.finite(share) && share >= 0.9) {
    stop(
      "The Conley kernel links ", round(100 * share), " percent of all pairs of observations ",
      "(weighted by the kernel), so the standard errors would shrink toward zero, as with a single ",
      "cluster. Use a smaller `cutoff`, or give `time` so that only observations in the same period are linked."
    )
  }
  kernel
}

# Kernel-weighted share of all pairs of observations that are linked ------------
.conley_link_share <- function(kernel) {
  n <- kernel$n
  if (n < 2L) {
    return(NA_real_)
  }
  total <- 0
  pr <- kernel$pairs
  for (rows in kernel$period_rows) {
    cnt <- tabulate(kernel$loc[rows], nbins = kernel$n_loc)
    total <- total + sum(cnt * (cnt - 1) / 2)
    if (length(pr$i)) {
      total <- total + sum(pr$w * cnt[pr$i] * cnt[pr$j])
    }
  }
  if (!is.null(kernel$serial) && length(kernel$serial$w)) {
    total <- total + sum(kernel$serial$w)
  }
  total / (n * (n - 1) / 2)
}

# Location pairs l < m within the cutoff and their kernel weights -------------
.conley_location_pairs <- function(lat, lon, cutoff, distance, kernel, block = 256L) {
  L <- length(lat)
  if (L < 2L) {
    return(list(i = integer(0), j = integer(0), w = numeric(0)))
  }
  radius <- 6371
  ord <- order(lat)
  lat_s <- lat[ord]
  lon_s <- lon[ord]
  band <- if (identical(distance, "haversine")) cutoff / (pi * radius / 180) else cutoff
  to_rad <- pi / 180

  pi_out <- list()
  pj_out <- list()
  w_out <- list()
  for (start in seq.int(1L, L, by = block)) {
    ii <- start:min(L, start + block - 1L)
    hi <- findInterval(lat_s[max(ii)] + band, lat_s)
    if (hi <= min(ii)) next
    jj <- (min(ii) + 1L):hi

    if (identical(distance, "haversine")) {
      p1 <- lat_s[ii] * to_rad
      p2 <- lat_s[jj] * to_rad
      dphi <- outer(p1, p2, "-")
      dlam <- outer(lon_s[ii] * to_rad, lon_s[jj] * to_rad, "-")
      a <- sin(dphi / 2)^2 + outer(cos(p1), cos(p2)) * sin(dlam / 2)^2
      D <- 2 * radius * asin(pmin(sqrt(a), 1))
    } else {
      D <- sqrt(outer(lat_s[ii], lat_s[jj], "-")^2 + outer(lon_s[ii], lon_s[jj], "-")^2)
    }
    keep <- which(D < cutoff & outer(ii, jj, "<"), arr.ind = TRUE)
    if (!nrow(keep)) next
    d <- D[keep]
    pi_out[[length(pi_out) + 1L]] <- ord[ii[keep[, 1]]]
    pj_out[[length(pj_out) + 1L]] <- ord[jj[keep[, 2]]]
    w_out[[length(w_out) + 1L]] <- if (identical(kernel, "bartlett")) 1 - d / cutoff else rep(1, length(d))
  }
  list(i = unlist(pi_out, use.names = FALSE),
       j = unlist(pj_out, use.names = FALSE),
       w = unlist(w_out, use.names = FALSE))
}

# Same-unit observation pairs up to `lag` periods apart ------------------------
.conley_serial_pairs <- function(unit, time, lag) {
  if (anyNA(unit) || anyNA(time)) {
    stop("Conley unit and time variables contain missing values in the estimation sample.")
  }
  if (!(is.numeric(time) || inherits(time, "Date"))) {
    stop("Serial Conley correlation needs a numeric or Date `time` variable.")
  }
  t_num <- as.numeric(time)
  key <- paste(unit, t_num)
  if (anyDuplicated(key)) {
    stop("Serial Conley correlation needs at most one observation per unit and period.")
  }
  # Period index on the grid of observed periods, so gaps count as periods
  steps <- sort(unique(t_num))
  t_idx <- match(t_num, steps)
  key_idx <- paste(unit, t_idx)
  i <- integer(0)
  j <- integer(0)
  w <- numeric(0)
  for (l in seq_len(lag)) {
    partner <- match(paste(unit, t_idx + l), key_idx)
    ok <- which(!is.na(partner))
    i <- c(i, ok)
    j <- c(j, partner[ok])
    w <- c(w, rep(1 - l / (lag + 1), length(ok)))
  }
  list(i = i, j = j, w = w)
}


## ---- Score cross-products ----------------------------------------------------

# A'KB for the dependence structure of `vcov`; `dep` holds cluster ids or the
# prepared Conley kernel.
.dep_cross <- function(A, B = A, vcov, dep = NULL) {
  A <- as.matrix(A)
  B <- as.matrix(B)
  switch(
    vcov,
    cluster = crossprod(rowsum(A, dep, reorder = FALSE), rowsum(B, dep, reorder = FALSE)),
    conley = .conley_cross(A, B, dep),
    crossprod(A, B)
  )
}

.conley_cross <- function(A, B, kern) {
  if (!inherits(kern, "spliv_conley_kernel")) {
    stop("Internal error: Conley covariance requested without a prepared kernel.")
  }
  out <- matrix(0, ncol(A), ncol(B))
  pr <- kern$pairs
  has_pairs <- length(pr$i) > 0L

  # Spatial part: within each period, sum scores by location, then weight
  # location pairs.
  for (rows in kern$period_rows) {
    loc_t <- kern$loc[rows]
    At <- matrix(0, kern$n_loc, ncol(A))
    Bt <- matrix(0, kern$n_loc, ncol(B))
    sA <- rowsum(A[rows, , drop = FALSE], loc_t)
    sB <- rowsum(B[rows, , drop = FALSE], loc_t)
    At[as.integer(rownames(sA)), ] <- sA
    Bt[as.integer(rownames(sB)), ] <- sB
    out <- out + crossprod(At, Bt)
    if (has_pairs) {
      out <- out +
        crossprod(At[pr$i, , drop = FALSE] * pr$w, Bt[pr$j, , drop = FALSE]) +
        crossprod(At[pr$j, , drop = FALSE] * pr$w, Bt[pr$i, , drop = FALSE])
    }
  }

  # Serial part: same unit, different periods
  sr <- kern$serial
  if (!is.null(sr) && length(sr$i)) {
    out <- out +
      crossprod(A[sr$i, , drop = FALSE] * sr$w, B[sr$j, , drop = FALSE]) +
      crossprod(A[sr$j, , drop = FALSE] * sr$w, B[sr$i, , drop = FALSE])
  }
  out
}

# Small-sample factor applied to the meat
.dep_factor <- function(vcov, n, k, dep = NULL) {
  switch(
    vcov,
    hc0 = 1,
    hc1 = n / max(1, n - k),
    cluster = {
      G <- if (is.factor(dep)) nlevels(dep) else length(unique(dep))
      (G / (G - 1)) * ((n - 1) / max(1, n - k))
    },
    conley = 1,
    1
  )
}

# Set negative eigenvalues of a symmetric matrix to zero (Conley only)
.psd_tolerance <- function(values) {
  sqrt(.Machine$double.eps) * max(1, abs(values))
}

.psd_ok <- function(V) {
  values <- eigen((V + t(V)) / 2, symmetric = TRUE, only.values = TRUE)$values
  all(values >= -.psd_tolerance(values))
}

.psd_fix <- function(V) {
  V <- (V + t(V)) / 2
  e <- eigen(V, symmetric = TRUE)
  if (all(e$values >= -.psd_tolerance(e$values))) {
    return(V)
  }
  out <- e$vectors %*% (pmax(e$values, 0) * t(e$vectors))
  dimnames(out) <- dimnames(V)
  out
}
