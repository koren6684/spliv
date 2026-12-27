#' Sensitivity to two features of the direct effect at once
#'
#' With `method = "uci"`, the surface varies the size of the direct effect and
#' one feature of its pattern, such as how far from a border it reaches. With
#' `method = "ltz"`, it varies the prior mean and standard deviation of the
#' direct effect.
#'
#' @inheritParams spliv
#' @param method `"uci"` or `"ltz"`.
#' @param delta_grid Values of `delta`, the bound or the prior standard
#'   deviation of the direct effect.
#' @param pattern For `"uci"`, a function that takes one number and returns a
#'   [spliv_pattern()] or [spliv_spillover()].
#' @param pattern_values For `"uci"`, the numbers to pass to `pattern`.
#' @param mean_grid For `"ltz"`, values of the prior mean.
#'
#' @return A data frame of class `spliv_surface` with the interval for every
#'   combination of `x` (the feature of the pattern, or the prior mean) and
#'   `delta`. The attribute `tipping_point` holds the exact `delta` that overturns
#'   the result for each `x`.
#' @export
#' @examples
#' set.seed(1)
#' d <- data.frame(z = rnorm(300), km = runif(300, 0, 100))
#' d$x <- d$z + rnorm(300)
#' d$y <- d$x + rnorm(300)
#' near_border <- function(reach) spliv_pattern("Near the border", function(d) d$km < reach)
#' s <- spliv_sensitivity_surface(y ~ x | z, d, delta_grid = seq(0, 1, 0.1),
#'                                pattern = near_border, pattern_values = c(10, 25, 50, 100))
#' plot(s, xlab = "Reach of the direct effect (km)")
spliv_sensitivity_surface <- function(formula, data, fe = NULL, vcov = "iid", cluster = NULL,
                                      method = c("uci", "ltz"), delta_grid = seq(0, 0.2, by = 0.01),
                                      pattern = NULL, pattern_values = NULL, mean_grid = NULL,
                                      violation_pattern = NULL, bpe_design = NULL,
                                      scale_instrument = c("residual_sd", "none"), level = 0.95) {
  method <- match.arg(method)
  scale_instrument <- match.arg(scale_instrument)
  check_level(level)
  check_delta_grid(delta_grid)
  if (method == "uci" && (!is.function(pattern) || !length(pattern_values))) {
    stop("`method = \"uci\"` needs `pattern`, a function that returns a pattern, and `pattern_values`.")
  }
  if (method == "ltz" && !length(mean_grid)) {
    stop("`method = \"ltz\"` needs `mean_grid`, the prior means.")
  }

  design <- iv_design(formula, data, fe, vcov, cluster, bpe_design)
  if (ncol(design$X) > 1L) {
    stop("Surfaces need a model with one treatment.")
  }
  warn_if_weak(design)
  instruments <- colnames(design$channel)
  term_for <- function(p) sensitivity_terms(design, direct_effect(design, p, data, method, scale_instrument)$G)[[1L]]

  # One curve of intervals and one tipping point for each value of x
  if (method == "uci") {
    curves <- lapply(pattern_values, function(value) {
      term <- term_for(pattern(value))
      fits <- lapply(delta_grid, function(delta) uci_row(term, uci_bounds(delta, instruments), level))
      list(rows = data.frame(x = value, delta = delta_grid, do.call(rbind, fits)),
           tipping = data.frame(x = value, delta = tipping_point(term, method, level)))
    })
  } else {
    term <- term_for(violation_pattern)
    curves <- lapply(mean_grid, function(mu) {
      fits <- lapply(delta_grid, function(delta) ltz_row(term, ltz_prior(list(mu = mu, Omega = delta^2), 0, instruments), level))
      moved <- term
      moved$estimate <- term$estimate - mu * sum(term$shift)
      list(rows = data.frame(x = mu, delta = delta_grid, do.call(rbind, fits)),
           tipping = data.frame(x = mu, delta = tipping_point(moved, method, level)))
    })
  }
  structure(
    do.call(rbind, lapply(curves, `[[`, "rows")),
    class = c("spliv_surface", "data.frame"),
    tipping_point = do.call(rbind, lapply(curves, `[[`, "tipping")),
    estimate = design$beta[[1L]]
  )
}

#' @param x The result of `spliv_sensitivity_surface()`.
#' @param xlab,ylab Axis labels.
#' @param ... Passed to [graphics::image()].
#' @details The plot shows the end of the interval that is closest to zero. The
#'   thick line marks the direct effect that overturns the result.
#' @rdname spliv_sensitivity_surface
#' @export
plot.spliv_surface <- function(x, xlab = "x", ylab = expression(delta), ...) {
  across <- sort(unique(x$x))
  up <- sort(unique(x$delta))
  bound <- matrix(NA_real_, length(across), length(up))
  bound[cbind(match(x$x, across), match(x$delta, up))] <-
    if (attr(x, "estimate") > 0) x$conf.low else x$conf.high
  limit <- max(abs(bound))
  graphics::image(across, up, bound, zlim = c(-limit, limit), xlab = xlab, ylab = ylab,
                  col = grDevices::hcl.colors(65, "Blue-Red 3", rev = TRUE, alpha = 0.6), ...)
  graphics::contour(across, up, bound, add = TRUE, col = "grey30")
  tip <- attr(x, "tipping_point")
  graphics::lines(tip$x, tip$delta, lwd = 3)
  invisible(x)
}
