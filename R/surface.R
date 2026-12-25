## ============================================================================
## Two-dimensional sensitivity surfaces
##
## UCI: violation strength (delta) against a parameter of the violation
## pattern, such as how far a spatial direct effect reaches. Each pattern value
## gives one direct-effect regressor G; the closed-form terms of
## R/core_mats.R then give the UCI interval for every delta at once.
##
## LTZ: prior mean against prior SD of the direct effect, using
##   beta(mu) = beta0 - A mu s,   var(mu, sd) = V0 + A^2 sd^2 s^2,
## where s is 1 / residual SD of the instrument for a uniform violation and 1
## for a pattern.
## ============================================================================

#' Two-Dimensional Sensitivity Surface
#'
#' Computes the confidence interval for a treatment effect over a grid of two
#' sensitivity parameters, for a contour plot with [plot.spliv_surface()].
#'
#' With `method = "uci"`, the axes are the violation bound `delta` and a
#' parameter of a family of violation patterns, such as how far a spatial
#' direct effect reaches. `pattern` is a function that takes one value of the
#' parameter and returns a [spliv_pattern()]. With `method = "ltz"`, the axes
#' are the prior SD (`delta_grid`) and the prior mean (`mean_grid`) of the
#' direct effect, with or without a single `violation_pattern`. With several
#' excluded instruments, each instrument's direct effect gets that prior mean
#' and SD, independently, as a scalar LTZ prior does.
#'
#' Both work with a `bpe_design` passed through `...`, in which case the
#' direct effect is the BPE transport violation.
#'
#' @inheritParams spliv_sensitivity_path
#' @param method `"uci"` or `"ltz"`.
#' @param delta_grid Values of the violation bound (UCI) or prior SD (LTZ).
#' @param pattern For UCI, a function of one argument returning a
#'   [spliv_pattern()].
#' @param pattern_values Values passed to `pattern`.
#' @param pattern_label Axis label for `pattern_values`.
#' @param mean_grid For LTZ, values of the prior mean.
#' @param violation_pattern For LTZ, an optional single [spliv_pattern()].
#' @param term Coefficient to report. Defaults to the endogenous treatment.
#' @param level Confidence level.
#' @param ... Further arguments to [spliv()], such as `fe`, `vcov`, `cluster`,
#'   or `bpe_design`.
#'
#' @return A data frame of class `spliv_surface` with one row per grid point:
#'   the two axis values (`x`, `y`), `conf.low`, `conf.high`, `estimate` (LTZ
#'   only), `bound` (the interval endpoint closest to zero, on the side of the
#'   baseline estimate), and `excludes_zero`. The attribute `frontier` holds,
#'   for each `x`, the exact `y` at which the interval first includes zero.
#'
#' @examples
#' set.seed(1)
#' n <- 400
#' d <- data.frame(z = rnorm(n), dist = runif(n, 0, 300))
#' d$x <- d$z + rnorm(n)
#' d$y <- 0.6 * d$x + rnorm(n)
#' decay <- function(h) spliv_pattern(~ exp(-dist / h), name = "Distance decay",
#'                                    rationale = "Spillovers fade with distance.")
#' s <- spliv_sensitivity_surface(y ~ x | z, d, method = "uci",
#'                                delta_grid = seq(0, 0.5, by = 0.05),
#'                                pattern = decay, pattern_values = c(25, 50, 100, 200),
#'                                pattern_label = "Decay distance (km)", vcov = "hc1")
#' head(s)
#' attr(s, "frontier")
#' @export
spliv_sensitivity_surface <- function(formula,
                                      data,
                                      method = c("uci", "ltz"),
                                      delta_grid = seq(0, 0.2, length.out = 41),
                                      pattern = NULL,
                                      pattern_values = NULL,
                                      pattern_label = "Pattern parameter",
                                      mean_grid = NULL,
                                      violation_pattern = NULL,
                                      term = NULL,
                                      level = 0.95,
                                      ...) {
  method <- match.arg(method)
  delta_grid <- sort(unique(as.numeric(delta_grid)))
  if (!length(delta_grid) || any(!is.finite(delta_grid)) || any(delta_grid < 0)) {
    stop("`delta_grid` must contain non-negative finite values.")
  }
  dots <- list(...)
  reserved <- intersect(names(dots), c("method", "delta", "prior", "grid", ".prepared", ".prepare_only"))
  if (length(reserved)) {
    stop("`spliv_sensitivity_surface()` controls ", paste0("`", reserved, "`", collapse = ", "), ".")
  }
  zcrit <- stats::qnorm(1 - (1 - level) / 2)

  # ---- Base design, prepared once ------------------------------------------
  prepared <- do.call(.spliv_impl, c(
    list(formula = formula, data = data, method = method, delta = 0,
         violation_pattern = if (identical(method, "ltz")) violation_pattern else NULL,
         .prepare_only = TRUE),
    dots
  ))
  if (isTRUE(prepared$bpe_diagnostics$not_applicable)) {
    stop(prepared$bpe_diagnostics$message, call. = FALSE)
  }
  X <- prepared$X
  Z <- prepared$Z
  term <- term %||% .surface_default_term(prepared)
  j <- match(term, colnames(X))
  if (is.na(j)) {
    stop("`term` must be one of: ", paste(colnames(X), collapse = ", "))
  }
  iv_design <- prepared$iv_design %||%
    .prepare_iv_2sls_design(X = X, Z = Z, vcov = prepared$vcov, cluster_id = prepared$cluster_id,
                            df_fe = prepared$df_fe %||% 0)
  terms_for <- function(G) {
    .iv_sensitivity_terms(prepared$y, X, Z, G, vcov = prepared$vcov,
                          cluster_id = prepared$cluster_id, prepared_design = iv_design)
  }

  if (identical(method, "uci")) {
    if (!is.function(pattern) || is.null(pattern_values) || !length(pattern_values)) {
      stop("UCI surfaces need `pattern` (a function returning a spliv_pattern) and `pattern_values`. ",
           "For one pattern, use spliv_sensitivity_path().")
    }
    rows <- list()
    frontier <- numeric(length(pattern_values))
    for (i in seq_along(pattern_values)) {
      pat <- pattern(pattern_values[[i]])
      if (!inherits(pat, "spliv_pattern")) {
        stop("`pattern` must return a spliv_pattern() object.")
      }
      G <- .surface_pattern_regressor(prepared, pat, data)
      tm <- terms_for(G)
      lo <- hi <- numeric(length(delta_grid))
      for (k in seq_along(delta_grid)) {
        ev <- .iv_sensitivity_eval(tm, j, .uci_box_points(tm, rep(delta_grid[k], ncol(G))))
        lo[k] <- min(ev$estimate - zcrit * ev$se)
        hi[k] <- max(ev$estimate + zcrit * ev$se)
      }
      rows[[i]] <- data.frame(x = pattern_values[[i]], y = delta_grid, conf.low = lo, conf.high = hi)
      frontier[i] <- .exact_tipping_points(tm, method = "uci", level = level, g1 = rep(1, ncol(G)),
                                           Omega1 = diag(1, ncol(G)), coef_names = colnames(X))[[j]]
    }
    out <- do.call(rbind, rows)
    out$estimate <- NA_real_
    baseline <- .iv_sensitivity_eval(tm, j, 0)$estimate
    labels <- c(x = pattern_label, y = "Violation bound (delta)")
    frontier <- data.frame(x = pattern_values, y = frontier)
  } else {
    if (is.null(mean_grid) || !length(mean_grid)) {
      stop("LTZ surfaces need `mean_grid`, the prior means of the direct effect.")
    }
    # One direct effect per excluded instrument (patterned or uniform), each
    # with prior mean x and prior SD y, independently: the estimate moves by
    # sum_k A_jk m and its variance grows by y^2 sum_k A_jk^2.
    state <- prepared$violation_pattern_state
    if (!is.null(state)) {
      G <- as.matrix(state$direct_effect)
      s <- rep(1, ncol(G))
    } else {
      z_name <- .spliv_excluded_instruments(X, Z)
      G <- Z[, z_name, drop = FALSE]
      s <- if (identical(prepared$scale_instrument, "none")) rep(1, length(z_name)) else
        1 / as.numeric(prepared$residualized_instrument_sd[z_name])
    }
    tm <- terms_for(G)
    b0 <- tm$beta0[j]
    a_k <- tm$A[j, ] * s
    a <- sum(a_k)
    a_sd <- sqrt(sum(a_k^2))
    V0 <- tm$vcov0[j, j]
    grid <- expand.grid(x = as.numeric(mean_grid), y = delta_grid)
    est <- b0 - a * grid$x
    se <- sqrt(V0 + a_sd^2 * grid$y^2)
    out <- data.frame(x = grid$x, y = grid$y, conf.low = est - zcrit * se, conf.high = est + zcrit * se,
                      estimate = est)
    baseline <- b0
    labels <- c(x = "Prior mean of the direct effect", y = "Prior SD of the direct effect")
    # Prior SD at which the interval first includes zero, for each prior mean
    m <- as.numeric(mean_grid)
    reach <- (b0 - a * m)^2 / zcrit^2 - V0
    frontier <- data.frame(
      x = m,
      y = ifelse(reach <= 0, 0, if (a_sd == 0) Inf else sqrt(pmax(reach, 0)) / a_sd)
    )
  }

  sgn <- if (baseline >= 0) 1 else -1
  out$bound <- if (sgn > 0) out$conf.low else out$conf.high
  out$excludes_zero <- out$conf.low > 0 | out$conf.high < 0
  out$term <- term
  out$method <- method
  out <- out[, c("method", "term", "x", "y", "estimate", "conf.low", "conf.high", "bound", "excludes_zero")]
  structure(
    out,
    class = c("spliv_surface", "data.frame"),
    frontier = frontier,
    labels = labels,
    baseline = baseline,
    level = level
  )
}

#' Contour Plot of a Sensitivity Surface
#'
#' Draws the interval endpoint closest to zero over the two sensitivity
#' parameters, with the frontier where the interval first includes zero. Uses
#' ggplot2 when it is installed and base graphics otherwise.
#'
#' @param x A `spliv_surface` from [spliv_sensitivity_surface()].
#' @param fill `"bound"` (the interval endpoint closest to zero) or
#'   `"excludes_zero"`.
#' @param main Plot title.
#' @param ... Unused.
#' @return A ggplot object when ggplot2 is installed; otherwise `x`,
#'   invisibly.
#' @export
plot.spliv_surface <- function(x, fill = c("bound", "excludes_zero"), main = NULL, ...) {
  fill <- match.arg(fill)
  labs <- attr(x, "labels")
  frontier <- attr(x, "frontier")
  frontier <- frontier[is.finite(frontier$y) & frontier$y <= max(x$y), , drop = FALSE]
  main <- main %||% paste0(toupper(x$method[1]), " sensitivity for ", x$term[1])
  legend_lab <- if (fill == "bound") "Interval bound\nnearest zero" else "Interval\nexcludes zero"

  if (requireNamespace("ggplot2", quietly = TRUE)) {
    # Cells span halfway to neighboring grid values, so uneven grids tile
    df <- .surface_cells(as.data.frame(x))
    p <- ggplot2::ggplot(df)
    if (fill == "bound") {
      p <- p +
        ggplot2::geom_rect(ggplot2::aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = bound)) +
        ggplot2::scale_fill_gradient2(low = "#b2182b", mid = "#f7f7f7", high = "#2166ac", midpoint = 0)
    } else {
      p <- p +
        ggplot2::geom_rect(ggplot2::aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = excludes_zero)) +
        ggplot2::scale_fill_manual(values = c(`TRUE` = "#2166ac", `FALSE` = "#d9d9d9"))
    }
    if (nrow(frontier)) {
      p <- p + ggplot2::geom_line(data = frontier, ggplot2::aes(x = x, y = y),
                                  linewidth = 0.8, colour = "black")
    }
    p <- p +
      ggplot2::labs(x = labs[["x"]], y = labs[["y"]], fill = legend_lab, title = main) +
      ggplot2::theme_minimal()
    return(p)
  }

  # Base graphics fallback
  xs <- sort(unique(x$x))
  ys <- sort(unique(x$y))
  zmat <- matrix(NA_real_, length(xs), length(ys))
  val <- if (fill == "bound") x$bound else as.numeric(x$excludes_zero)
  zmat[cbind(match(x$x, xs), match(x$y, ys))] <- val
  lim <- max(abs(val), na.rm = TRUE)
  cols <- grDevices::colorRampPalette(c("#b2182b", "#f7f7f7", "#2166ac"))(64)
  graphics::image(xs, ys, zmat, col = cols, zlim = if (fill == "bound") c(-lim, lim) else c(0, 1),
                  xlab = labs[["x"]], ylab = labs[["y"]], main = main)
  if (nrow(frontier)) {
    graphics::lines(frontier$x, frontier$y, lwd = 2)
  }
  invisible(x)
}

# Cell edges halfway between neighboring grid values ----------------------------
.surface_cells <- function(df) {
  edges <- function(v) {
    u <- sort(unique(v))
    if (length(u) == 1L) {
      return(list(lo = u - 0.5, hi = u + 0.5, u = u))
    }
    mid <- (u[-1] + u[-length(u)]) / 2
    list(lo = c(u[1] - (mid[1] - u[1]), mid), hi = c(mid, u[length(u)] + (u[length(u)] - mid[length(mid)])), u = u)
  }
  ex <- edges(df$x)
  ey <- edges(df$y)
  ix <- match(df$x, ex$u)
  iy <- match(df$y, ey$u)
  df$xmin <- ex$lo[ix]
  df$xmax <- ex$hi[ix]
  df$ymin <- pmax(ey$lo[iy], if (min(ey$u) >= 0) 0 else -Inf)
  df$ymax <- ey$hi[iy]
  df
}

# Endogenous treatment, the default term
.surface_default_term <- function(prepared) {
  if (!is.null(prepared$bpe_joint)) {
    return(prepared$bpe_joint$x_name)
  }
  x <- setdiff(colnames(prepared$X), colnames(prepared$Z))
  if (length(x)) x[1] else colnames(prepared$X)[1]
}

# Direct-effect regressor of one pattern, on the prepared design
.surface_pattern_regressor <- function(prepared, pattern, data) {
  fe_present <- isTRUE(prepared$fe_present)
  state <- if (!is.null(prepared$bpe_joint)) {
    .bpe_transport_state(
      violation_pattern = pattern, data = data, sample_idx = prepared$parsed$keep,
      Z = prepared$Z, W = prepared$W, fe_present = fe_present,
      joint = prepared$bpe_joint, scale_instrument = prepared$scale_instrument
    )
  } else {
    .prepare_violation_pattern(
      violation_pattern = pattern, data = data, sample_idx = prepared$parsed$keep,
      X = prepared$X, Z = prepared$Z,
      residualized_instrument_sd = prepared$residualized_instrument_sd,
      scale_instrument = prepared$scale_instrument,
      W = prepared$W, fe_present = fe_present
    )
  }
  as.matrix(state$direct_effect)
}
