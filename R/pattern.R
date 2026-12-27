#' Where and when the instrument may affect the outcome directly
#'
#' Describes a violation of the exclusion restriction that is stronger in some
#' places or periods than in others. Pass the result to the `violation_pattern`
#' argument of [spliv()], [spliv_sensitivity_path()] or [spliv_ri()].
#'
#' @param name A short name.
#' @param pattern The relative size of the direct effect in each row of the
#'   data: a one-sided formula such as `~ distance` or `~ region == "Sahel"`, a
#'   function of the data, or a vector with one value per row.
#' @param rationale Optional. Why the direct effect should follow this pattern.
#' @param normalize How the pattern is scaled. With `"mean_abs"`, the default,
#'   `delta` is the average size of the direct effect in the sample, so patterns
#'   can be compared with each other and with a uniform direct effect. With
#'   `"max_abs"`, `delta` is the size where the pattern peaks; with `"sd"`, the
#'   pattern has a standard deviation of one; with `"effective"`, the pattern
#'   moves the estimate exactly as much as a uniform direct effect of size
#'   `delta`; and `"none"` uses the pattern as it is.
#' @param center Subtract the mean of the pattern first?
#'
#' @return An object of class `spliv_pattern`.
#' @seealso [spliv_spillover()] for direct effects that come from nearby places.
#' @export
#' @examples
#' remote <- spliv_pattern("Remote areas", ~ travel_time)
#' early  <- spliv_pattern("Before 2000", ~ year < 2000)
spliv_pattern <- function(name, pattern, rationale = NULL,
                          normalize = c("mean_abs", "max_abs", "sd", "effective", "none"),
                          center = FALSE) {
  if (is.character(pattern) && length(pattern) == 1L) {
    pattern <- stats::reformulate(pattern)
  }
  is_formula <- inherits(pattern, "formula") && length(pattern) == 2L
  if (!is_formula && !is.function(pattern) && !is.numeric(pattern) && !is.logical(pattern)) {
    stop("`pattern` must be a one-sided formula, a function of the data, or a numeric or logical vector.")
  }
  structure(
    list(name = name, pattern = pattern, rationale = rationale,
         normalize = match.arg(normalize), center = center),
    class = "spliv_pattern"
  )
}

# The pattern in the estimation sample, normalized among the rows in `where`
pattern_values <- function(pattern, data, rows, where = rep(TRUE, length(rows))) {
  rule <- pattern$pattern
  d <- if (is.function(rule)) {
    rule(data)
  } else if (inherits(rule, "formula")) {
    eval(rule[[2L]], data, environment(rule))
  } else {
    rule
  }
  if (length(d) == 1L) {
    d <- rep(d, nrow(data))
  }
  if (!is.numeric(d) && !is.logical(d) || length(d) != nrow(data)) {
    stop("The pattern `", pattern$name, "` must give one number per row of `data`.")
  }
  d <- as.numeric(d)[rows]
  if (!all(is.finite(d))) {
    stop("The pattern `", pattern$name, "` is missing or infinite in part of the estimation sample.")
  }
  if (pattern$center) {
    d <- d - mean(d[where])
  }
  size <- switch(pattern$normalize,
    mean_abs = mean(abs(d[where])),
    sd = stats::sd(d[where]),
    none = 1,
    max(abs(d[where]))
  )
  if (!is.finite(size) || size == 0 || all(d[where] == 0)) {
    stop("The pattern `", pattern$name, "` does not vary or is zero throughout the estimation sample.")
  }
  d / size
}

# The regressors of the direct effect, one per instrument, scaled so that their
# coefficients are in units of `delta`; and the effective weight, which compares
# the shift in the estimate with that of a uniform direct effect
direct_effect <- function(design, pattern, data, method, scale_instrument) {
  unit <- if (scale_instrument == "none") 1 else design$sd_z
  uniform <- sweep(design$channel, 2, unit, "/")
  if (is.null(pattern)) {
    return(list(G = uniform, weight = 1))
  }
  if (!inherits(pattern, c("spliv_pattern", "spliv_spillover"))) {
    stop("`violation_pattern` must come from spliv_pattern() or spliv_spillover().")
  }
  if (ncol(design$X) > 1L) {
    stop("Patterns need a model with one treatment.")
  }
  received <- pattern
  G <- uniform
  if (inherits(pattern, "spliv_spillover")) {
    if (!is.null(design$bpe)) {
      stop("Spillovers cannot be combined with a BPE design.")
    }
    G <- sweep(nearby_average(pattern, design$data, design$channel), 2, unit, "/")
    received <- pattern$received
  }
  if (!is.null(received)) {
    where <- if (is.null(design$bpe)) rep(TRUE, design$n) else !design$bpe$in_subset
    G <- G * pattern_values(received, data, design$rows, where)
  }

  size <- if (method == "uci") function(a) sum(abs(a)) else function(a) sqrt(sum(a^2))
  shift <- drop(crossprod(design$P, G))
  shift_uniform <- drop(crossprod(design$P, uniform))
  weight <- size(shift) / size(shift_uniform)
  by_instrument <- stats::setNames(shift / shift_uniform, colnames(design$channel))
  if (identical(received$normalize, "effective")) {
    if (weight < 1e-8) {
      stop("The pattern `", pattern$name, "` has an effective weight of zero.")
    }
    G <- G / weight
    by_instrument <- by_instrument / weight
    weight <- 1
  }
  list(G = G, weight = weight, by_instrument = by_instrument)
}
