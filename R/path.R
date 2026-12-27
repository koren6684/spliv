#' How the result changes as the direct effect grows
#'
#' Computes the interval of [spliv()] for a range of `delta` values, and the
#' exact value at which it first includes zero.
#'
#' @inheritParams spliv
#' @param method `"uci"`, `"ltz"`, or `"ar"`.
#' @param delta_grid Values of `delta`.
#'
#' @return A data frame of class `spliv_sensitivity_path` with one row per
#'   treatment and value of `delta`. The attribute `residual_outcome_sd` is the
#'   standard deviation of the outcome net of controls and fixed effects, which
#'   can be used to report `delta` as a share of the variation in the outcome.
#' @seealso [spliv_tipping_point()]
#' @export
#' @examples
#' set.seed(1)
#' d <- data.frame(z = rnorm(300), distance = runif(300))
#' d$x <- d$z + rnorm(300)
#' d$y <- d$x + rnorm(300)
#' path <- spliv_sensitivity_path(y ~ x | z, d, delta_grid = seq(0, 1, 0.1),
#'                                violation_pattern = spliv_pattern("Remote", ~ distance))
#' spliv_tipping_point(path)
#' plot(path)
spliv_sensitivity_path <- function(formula, data, fe = NULL, vcov = "iid", cluster = NULL,
                                   method = c("uci", "ltz", "ar"), delta_grid = seq(0, 0.2, by = 0.01),
                                   violation_pattern = NULL, bpe_design = NULL,
                                   scale_instrument = c("residual_sd", "none"), level = 0.95) {
  method <- match.arg(method)
  scale_instrument <- match.arg(scale_instrument)
  check_level(level)
  check_delta_grid(delta_grid)

  design <- iv_design(formula, data, fe, vcov, cluster, bpe_design)
  if (method != "ar") {
    warn_if_weak(design)
  }
  effect <- direct_effect(design, violation_pattern, data, method, scale_instrument)
  terms <- sensitivity_terms(design, effect$G)
  instruments <- colnames(design$channel)
  test <- if (method == "ar") ar_terms(design, effect$G)
  rows <- lapply(terms, function(term) {
    fits <- lapply(delta_grid, function(delta) {
      switch(method,
        uci = uci_row(term, uci_bounds(delta, instruments), level),
        ltz = ltz_row(term, ltz_prior(NULL, delta, instruments), level),
        ar = ar_row(term, ar_set(test, c(-delta, delta), level))
      )
    })
    data.frame(delta = delta_grid, do.call(rbind, fits), effective_weight = effect$weight)
  })

  tipping <- if (method == "ar") ar_tipping_point(test, level) else
    vapply(terms, tipping_point, 0, method = method, level = level)
  structure(
    do.call(rbind, rows),
    class = c("spliv_sensitivity_path", "data.frame"),
    tipping_point = stats::setNames(tipping, colnames(design$X)),
    residual_outcome_sd = design$sd_y
  )
}

#' The direct effect that overturns a result
#'
#' @param path The result of [spliv_sensitivity_path()].
#'
#' @return For each treatment, the smallest `delta` at which the interval
#'   includes zero. It is solved for exactly and does not depend on the grid of
#'   the path. The value is 0 if the interval already includes zero, and
#'   `Inf` if the direct effect does not move the estimate.
#' @export
spliv_tipping_point <- function(path) {
  if (!inherits(path, "spliv_sensitivity_path")) {
    stop("`path` must come from spliv_sensitivity_path().")
  }
  attr(path, "tipping_point")
}

#' @param x The result of [spliv_sensitivity_path()].
#' @param term The treatment to plot; the first one by default.
#' @param xlab,ylab Axis labels.
#' @param ... Passed to [plot()].
#' @rdname spliv_sensitivity_path
#' @export
plot.spliv_sensitivity_path <- function(x, term = x$term[1], xlab = expression(delta),
                                        ylab = paste("Effect of", term), ...) {
  path <- x[x$term == term, ]
  path <- path[order(path$delta), ]
  graphics::plot(range(path$delta), range(0, path$estimate, path$conf.low, path$conf.high, finite = TRUE),
                 type = "n", xlab = xlab, ylab = ylab, ...)
  edge <- graphics::par("usr")[3:4]                       # infinite intervals end at the frame
  graphics::polygon(c(path$delta, rev(path$delta)),
                    pmin(pmax(c(path$conf.low, rev(path$conf.high)), edge[1]), edge[2]),
                    border = NA, col = "grey85")
  graphics::lines(path$delta, path$estimate)
  graphics::abline(h = 0, lty = 2)
  tip <- attr(x, "tipping_point")[[term]]
  if (tip <= max(path$delta)) {
    graphics::abline(v = tip, lty = 3)
  }
  invisible(x)
}

check_delta_grid <- function(delta_grid) {
  if (!is.numeric(delta_grid) || !length(delta_grid) || !all(is.finite(delta_grid)) || any(delta_grid < 0)) {
    stop("`delta_grid` must contain non-negative numbers.")
  }
}
