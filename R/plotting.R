.resolve_plot_inputs <- function(formula_or_fit, data = NULL) {
  if (inherits(formula_or_fit, "spliv_fit") ||
      inherits(formula_or_fit, "plausexog_fit")) {
    fit <- formula_or_fit
    return(list(
      y = fit$internals$y,
      X = fit$internals$X,
      Z = fit$internals$Z,
      W = fit$internals$W,
      cluster_id = fit$internals$cluster_id,
      df_fe = fit$internals$df_fe %||% 0,
      vcov = fit$vcov,
      scale_instrument = fit$scale_instrument %||% "residual_sd",
      residualized_instrument_sd = fit$residualized_instrument_sd %||%
        .instrument_residual_sds(
          X = fit$internals$X,
          Z = fit$internals$Z,
          W = fit$internals$W,
          fe_present = FALSE
        ),
      coef_names = colnames(fit$internals$X),
      inst_names = colnames(fit$internals$Z)
    ))
  }

  if (is.null(data)) {
    stop("`data` is required when first argument is a formula.")
  }
  parsed <- .iv_parse(formula_or_fit, data)
  W <- .build_W_from_XZ(parsed$X, parsed$Z)
  list(
    y = parsed$y,
    X = parsed$X,
    Z = parsed$Z,
    W = W,
    cluster_id = NULL,
    df_fe = 0,
    vcov = "hc1",
    scale_instrument = "residual_sd",
    residualized_instrument_sd = .instrument_residual_sds(
      X = parsed$X,
      Z = parsed$Z,
      W = W,
      fe_present = FALSE
    ),
    coef_names = parsed$coef_names,
    inst_names = parsed$inst_names
  )
}

.plot_scale_delta <- function(values, inst_vary, residualized_instrument_sd, scale_instrument) {
  values <- as.numeric(values)
  if (identical(scale_instrument, "none")) {
    return(values)
  }
  sd_inst <- residualized_instrument_sd[inst_vary]
  if (any(!is.finite(sd_inst)) || any(sd_inst <= 0)) {
    stop(
      "Residualized instrument SD must be positive when `scale_instrument = 'residual_sd'`."
    )
  }
  values / sd_inst
}

#' Build LTZ Prior Matrices for Chosen Instruments
#'
#' Deprecated in spliv 0.3.0 and scheduled for removal in the next release. Use `spliv(method = "ltz", delta = ...)` instead.
#'
#' @param formula Formula or `spliv_fit`.
#' @param data Data frame when `formula` is a formula.
#' @param inst_vary Instrument(s) with non-degenerate prior.
#' @param mean Prior mean(s).
#' @param sd Prior sd(s).
#' @param vcov Vcov type.
#' @param cluster Optional cluster ids.
#'
#' @return List with `mu`, `omega`, and instrument names.
#' @examples
#' set.seed(9)
#' d <- data.frame(y = rnorm(60), x = rnorm(60), z = rnorm(60))
#' sp_prior_ltz(y ~ x | z, d, inst_vary = "z", sd = 0.1)
#' @export
sp_prior_ltz <- function(formula, data = NULL,
                             inst_vary,
                             mean = 0,
                             sd = 1,
                             vcov = c("hc1", "hc0", "iid", "cluster"),
                             cluster = NULL) {
  .spliv_deprecated("sp_prior_ltz()", '`spliv(method = "ltz", delta = ...)` or a `prior = list(mu = ..., Omega = ...)`')
  vcov <- match.arg(tolower(vcov), c("hc1", "hc0", "iid", "cluster"))
  inp <- .resolve_plot_inputs(formula, data)

  inst_vary <- as.character(inst_vary)
  if (!all(inst_vary %in% inp$inst_names)) {
    stop("inst_vary not found in instrument matrix Z.")
  }
  idx <- match(inst_vary, inp$inst_names)

  if (length(mean) == 1) mean <- rep(mean, length(idx))
  if (length(sd) == 1) sd <- rep(sd, length(idx))

  mu <- rep(0, length(inp$inst_names))
  mu[idx] <- mean
  omega <- matrix(0, length(inp$inst_names), length(inp$inst_names))
  omega[idx, idx] <- diag(sd^2, nrow = length(idx))

  # Raw units over every column of Z: the layout before spliv 0.3.2
  list(mu = mu, omega = omega, inst_names = inp$inst_names, raw = TRUE)
}

#' LTZ Sensitivity over Delta Grid
#'
#' Deprecated in spliv 0.3.0 and scheduled for removal in the next release. Use [spliv_sensitivity_path()] with `method = "ltz"` instead.
#'
#' @param formula Formula or `spliv_fit`.
#' @param data Data frame when `formula` is a formula.
#' @param term Coefficient name to track.
#' @param inst_vary Instrument(s) with plausible violation.
#' @param delta_grid Delta grid.
#' @param mean_fun Function mapping delta to prior mean.
#' @param sd_fun Function mapping delta to prior sd.
#' @param level Confidence level.
#' @param vcov Vcov type.
#' @param cluster Optional cluster ids.
#' @param scale_instrument One of `"residual_sd"` (default) or `"none"`.
#'
#' @return Data frame with sensitivity path.
#' @examples
#' set.seed(10)
#' d <- data.frame(y = rnorm(60), x = rnorm(60), z = rnorm(60))
#' sp_sensitivity_ltz_normal(y ~ x | z, d, term = "x", inst_vary = "z",
#'   delta_grid = c(0, 0.1), scale_instrument = "none")
#' @export
sp_sensitivity_ltz_normal <- function(formula, data = NULL,
                                          term,
                                          inst_vary,
                                          delta_grid,
                                          mean_fun = function(delta) 0,
                                          sd_fun = function(delta) delta,
                                          level = 0.95,
                                          vcov = c("hc1", "hc0", "iid", "cluster"),
                                          cluster = NULL,
                                          scale_instrument = c("residual_sd", "none")) {
  .spliv_deprecated("sp_sensitivity_ltz_normal()", '`spliv_sensitivity_path(method = "ltz")`')
  vcov <- match.arg(tolower(vcov), c("hc1", "hc0", "iid", "cluster"))
  scale_instrument <- match.arg(scale_instrument)
  inp <- .resolve_plot_inputs(formula, data)
  if (inherits(formula, "spliv_fit") || inherits(formula, "plausexog_fit")) {
    vcov <- inp$vcov
    if (missing(scale_instrument)) {
      scale_instrument <- inp$scale_instrument
    }
  }

  out <- vector("list", length(delta_grid))
  for (i in seq_along(delta_grid)) {
    d <- delta_grid[i]
    mean_val <- .plot_scale_delta(
      values = mean_fun(d),
      inst_vary = inst_vary,
      residualized_instrument_sd = inp$residualized_instrument_sd,
      scale_instrument = scale_instrument
    )
    sd_val <- .plot_scale_delta(
      values = sd_fun(d),
      inst_vary = inst_vary,
      residualized_instrument_sd = inp$residualized_instrument_sd,
      scale_instrument = scale_instrument
    )
    prior <- sp_prior_ltz(
      formula = formula,
      data = data,
      inst_vary = inst_vary,
      mean = mean_val,
      sd = sd_val,
      vcov = vcov,
      cluster = cluster
    )

    ltz <- .sp_ltz_mats(
      y = inp$y,
      X = inp$X,
      Z = inp$Z,
      mu = prior$mu,
      Omega = prior$omega,
      level = level,
      vcov = vcov,
      cluster_id = inp$cluster_id,
      df_fe = inp$df_fe,
      coef_names = inp$coef_names,
      inst_names = inp$inst_names
    )$table

    row <- ltz[ltz$term == term, , drop = FALSE]
    if (nrow(row) != 1) stop("term not found or duplicated: ", term)

    out[[i]] <- data.frame(
      delta = d,
      estimate = row$estimate,
      conf.low = row$conf.low,
      conf.high = row$conf.high,
      method = "LTZ (Normal prior)",
      row.names = NULL
    )
  }
  do.call(rbind, out)
}

#' UCI Sensitivity over Delta Grid
#'
#' Deprecated in spliv 0.3.0 and scheduled for removal in the next release. Use [spliv_sensitivity_path()] with `method = "uci"` instead.
#'
#' @param formula Formula or `spliv_fit`.
#' @param data Data frame when `formula` is a formula.
#' @param term Coefficient name to track.
#' @param inst_vary Instrument(s) whose gamma bounds vary.
#' @param delta_grid Delta grid.
#' @param gmin_fun Function mapping delta to lower bound.
#' @param gmax_fun Function mapping delta to upper bound.
#' @param grid Points per instrument bound.
#' @param level Confidence level.
#' @param vcov Vcov type.
#' @param cluster Optional cluster ids.
#' @param scale_instrument One of `"residual_sd"` (default) or `"none"`.
#'
#' @return Data frame with sensitivity path.
#' @examples
#' set.seed(11)
#' d <- data.frame(y = rnorm(60), x = rnorm(60), z = rnorm(60))
#' sp_sensitivity_uci_support(y ~ x | z, d, term = "x", inst_vary = "z",
#'   delta_grid = c(0, 0.1), grid = 5, scale_instrument = "none")
#' @export
sp_sensitivity_uci_support <- function(formula, data = NULL,
                                           term,
                                           inst_vary,
                                           delta_grid,
                                           gmin_fun = function(delta) -delta,
                                           gmax_fun = function(delta) delta,
                                           grid = 41,
                                           level = 0.95,
                                           vcov = c("hc1", "hc0", "iid", "cluster"),
                                           cluster = NULL,
                                           scale_instrument = c("residual_sd", "none")) {
  .spliv_deprecated("sp_sensitivity_uci_support()", '`spliv_sensitivity_path(method = "uci")`')
  vcov <- match.arg(tolower(vcov), c("hc1", "hc0", "iid", "cluster"))
  scale_instrument <- match.arg(scale_instrument)
  inp <- .resolve_plot_inputs(formula, data)
  if (inherits(formula, "spliv_fit") || inherits(formula, "plausexog_fit")) {
    vcov <- inp$vcov
    if (missing(scale_instrument)) {
      scale_instrument <- inp$scale_instrument
    }
  }

  inst_idx <- match(inst_vary, inp$inst_names)
  if (any(is.na(inst_idx))) {
    stop("Some `inst_vary` names were not found in Z.")
  }

  out <- vector("list", length(delta_grid))
  for (i in seq_along(delta_grid)) {
    d <- delta_grid[i]
    p <- length(inst_idx)
    gmin <- .plot_scale_delta(
      values = gmin_fun(d),
      inst_vary = inst_vary,
      residualized_instrument_sd = inp$residualized_instrument_sd,
      scale_instrument = scale_instrument
    )
    gmax <- .plot_scale_delta(
      values = gmax_fun(d),
      inst_vary = inst_vary,
      residualized_instrument_sd = inp$residualized_instrument_sd,
      scale_instrument = scale_instrument
    )
    if (length(gmin) == 1) gmin <- rep(gmin, p)
    if (length(gmax) == 1) gmax <- rep(gmax, p)
    steps <- if (length(grid) == 1) rep(grid, p) else grid

    gamma_grid <- .make_gamma_grid(gmin = gmin, gmax = gmax, steps = steps)
    ci <- .sp_uci_mats(
      y = inp$y,
      X = inp$X,
      Z = inp$Z,
      inst_idx = inst_idx,
      gamma_grid = gamma_grid,
      level = level,
      vcov = vcov,
      cluster_id = inp$cluster_id,
      df_fe = inp$df_fe,
      coef_names = inp$coef_names
    )

    row <- ci[ci$term == term, , drop = FALSE]
    if (nrow(row) != 1) stop("term not found or duplicated: ", term)

    out[[i]] <- data.frame(
      delta = d,
      estimate = NA_real_,
      conf.low = row$conf.low,
      conf.high = row$conf.high,
      method = "UCI (Support only)",
      row.names = NULL
    )
  }

  do.call(rbind, out)
}

#' LTZ Sensitivity with Normal Approximation to U(0, delta)
#'
#' Deprecated in spliv 0.3.0 and scheduled for removal in the next release. Use [spliv_sensitivity_path()] with `method = "ltz"` instead.
#'
#' @inheritParams sp_sensitivity_ltz_normal
#' @return Data frame with sensitivity path.
#' @examples
#' set.seed(12)
#' d <- data.frame(y = rnorm(60), x = rnorm(60), z = rnorm(60))
#' sp_sensitivity_ltz_uniform01_as_normal(y ~ x | z, d, term = "x",
#'   inst_vary = "z", delta_grid = c(0, 0.1), scale_instrument = "none")
#' @export
sp_sensitivity_ltz_uniform01_as_normal <- function(formula, data = NULL,
                                                       term, inst_vary, delta_grid,
                                                       level = 0.95,
                                                       vcov = c("hc1", "hc0", "iid", "cluster"),
                                                       cluster = NULL,
                                                       scale_instrument = c("residual_sd", "none")) {
  .spliv_deprecated("sp_sensitivity_ltz_uniform01_as_normal()", '`spliv_sensitivity_path(method = "ltz")`')
  out <- sp_sensitivity_ltz_normal(
    formula = formula,
    data = data,
    term = term,
    inst_vary = inst_vary,
    delta_grid = delta_grid,
    mean_fun = function(d) d / 2,
    sd_fun = function(d) sqrt(d^2 / 12),
    level = level,
    vcov = vcov,
    cluster = cluster,
    scale_instrument = scale_instrument
  )
  out$method <- "LTZ (Normal approx to U(0,delta))"
  out
}

.validate_sensitivity_delta_grid <- function(delta_grid) {
  delta_grid <- as.numeric(delta_grid)
  if (!length(delta_grid)) {
    stop("`delta_grid` must contain at least one value.")
  }
  if (any(!is.finite(delta_grid)) || any(delta_grid < 0)) {
    stop("`delta_grid` must contain non-negative finite values.")
  }
  delta_grid
}

.check_sensitivity_path_dots <- function(dots) {
  reserved <- c(
    "formula", "data", "method", "delta", "violation_pattern",
    ".prepared", ".prepare_only", ".prepare_path_cache"
  )
  bad_reserved <- intersect(names(dots), reserved)
  if (length(bad_reserved)) {
    stop(
      "`spliv_sensitivity_path()` controls ",
      paste(sprintf("`%s`", bad_reserved), collapse = ", "),
      "; remove those arguments from `...`."
    )
  }

  if (!is.null(dots$prior)) {
    stop("`spliv_sensitivity_path()` varies `delta` directly; do not supply `prior` in `...`.")
  }
  if (!is.null(dots$grid)) {
    if (!is.list(dots$grid)) {
      stop("`grid` must be a list when supplied through `...`.")
    }
    bad_grid <- intersect(names(dots$grid), c("delta", "gmin", "gmax"))
    if (length(bad_grid)) {
      stop(
        "`spliv_sensitivity_path()` controls the delta/theta range; remove ",
        paste(sprintf("`grid$%s`", bad_grid), collapse = ", "),
        " from `...`."
      )
    }
  }
}

.sensitivity_path_call_args <- function(formula, data, method, delta, violation_pattern, dots) {
  c(
    list(
      formula = formula,
      data = data,
      method = method,
      delta = delta,
      violation_pattern = violation_pattern
    ),
    dots
  )
}

.prepare_sensitivity_path_design <- function(formula, data, method, violation_pattern, dots) {
  args <- .sensitivity_path_call_args(
    formula = formula,
    data = data,
    method = method,
    delta = 0,
    violation_pattern = violation_pattern,
    dots = dots
  )
  args$.prepare_only <- TRUE
  args$.prepare_path_cache <- TRUE
  do.call(.spliv_impl, args)
}

.fit_for_sensitivity_delta <- function(formula, data, method, delta, violation_pattern, dots,
                                       prepared = NULL) {
  args <- .sensitivity_path_call_args(
    formula = formula,
    data = data,
    method = method,
    delta = delta,
    violation_pattern = violation_pattern,
    dots = dots
  )
  if (!is.null(prepared)) {
    args$.prepared <- prepared
  }
  do.call(.spliv_impl, args)
}

.extract_interval_column <- function(estimates, names_to_try) {
  for (nm in names_to_try) {
    if (nm %in% names(estimates)) {
      return(as.numeric(estimates[[nm]]))
    }
  }
  NULL
}

.baseline_reference_rows <- function(fit, method) {
  .extract_sensitivity_rows(
    fit = fit,
    delta = 0,
    method = method,
    baseline_ref = NULL,
    error_message = NA_character_
  )
}

.extract_sensitivity_rows <- function(fit,
                                      delta,
                                      method,
                                      baseline_ref = NULL,
                                      error_message = NA_character_) {
  estimates <- fit$estimates
  if (!is.data.frame(estimates)) {
    stop("`fit$estimates` must be a data frame.")
  }

  term <- estimates$term %||% colnames(fit$internals$X)
  conf_low <- .extract_interval_column(estimates, c("conf.low", "conf_low"))
  conf_high <- .extract_interval_column(estimates, c("conf.high", "conf_high"))
  if (is.null(conf_low) || is.null(conf_high)) {
    stop("Sensitivity extraction requires confidence interval columns in `fit$estimates`.")
  }

  raw_estimate <- .extract_interval_column(estimates, c("estimate"))
  if (is.null(raw_estimate) && length(fit$beta_hat) == length(term)) {
    raw_estimate <- as.numeric(fit$beta_hat)
  }
  if (is.null(raw_estimate)) {
    raw_estimate <- rep(NA_real_, length(term))
  }

  raw_se <- .extract_interval_column(estimates, c("std.error", "std_error", "se"))
  if (is.null(raw_se)) {
    raw_se <- rep(NA_real_, length(term))
  }

  midpoint <- ifelse(
    is.finite(conf_low) & is.finite(conf_high),
    0.5 * (conf_low + conf_high),
    NA_real_
  )

  if (is.null(baseline_ref)) {
    baseline_estimate <- raw_estimate
    baseline_estimate[!is.finite(baseline_estimate)] <- midpoint[!is.finite(baseline_estimate)]
    baseline_conf_low <- conf_low
    baseline_conf_high <- conf_high
  } else {
    idx <- match(term, baseline_ref$term)
    baseline_estimate <- baseline_ref$baseline_estimate[idx]
    baseline_conf_low <- baseline_ref$baseline_conf_low[idx]
    baseline_conf_high <- baseline_ref$baseline_conf_high[idx]
  }

  estimate_out <- raw_estimate
  estimate_out[!is.finite(estimate_out)] <- baseline_estimate[!is.finite(estimate_out)]

  contains_zero <- ifelse(
    is.finite(conf_low) & is.finite(conf_high),
    conf_low <= 0 & conf_high >= 0,
    NA
  )
  significant_at_level <- ifelse(is.na(contains_zero), NA, !contains_zero)

  crosses_baseline_sign <- rep(NA, length(term))
  positive_baseline <- is.finite(baseline_estimate) & baseline_estimate > 0
  negative_baseline <- is.finite(baseline_estimate) & baseline_estimate < 0
  crosses_baseline_sign[positive_baseline] <- conf_low[positive_baseline] <= 0
  crosses_baseline_sign[negative_baseline] <- conf_high[negative_baseline] >= 0

  pattern_info <- fit$violation_pattern
  pattern_name <- if (is.null(pattern_info)) {
    "Uniform direct effect"
  } else {
    pattern_info$name
  }
  pattern_type <- if (is.null(pattern_info)) {
    "uniform"
  } else {
    pattern_info$pattern_type %||% NA_character_
  }

  effective_weight <- if (is.null(pattern_info)) 1 else pattern_info$effective_weight %||% NA_real_

  data.frame(
    term = as.character(term),
    delta = as.numeric(delta),
    method = as.character(method),
    estimate = as.numeric(estimate_out),
    conf.low = as.numeric(conf_low),
    conf.high = as.numeric(conf_high),
    conf_low = as.numeric(conf_low),
    conf_high = as.numeric(conf_high),
    contains_zero = as.logical(contains_zero),
    pattern_name = rep(pattern_name, length(term)),
    pattern_type = rep(pattern_type, length(term)),
    violation_pattern_used = rep(!is.null(pattern_info), length(term)),
    effective_weight = rep(as.numeric(effective_weight), length(term)),
    scale_instrument = rep(fit$scale_instrument %||% NA_character_, length(term)),
    nobs = rep(length(fit$internals$y %||% numeric(0)), length(term)),
    se = as.numeric(raw_se),
    theta_min = if (identical(method, "uci")) rep(-delta, length(term)) else rep(NA_real_, length(term)),
    theta_max = if (identical(method, "uci")) rep(delta, length(term)) else rep(NA_real_, length(term)),
    baseline_estimate = as.numeric(baseline_estimate),
    baseline_conf_low = as.numeric(baseline_conf_low),
    baseline_conf_high = as.numeric(baseline_conf_high),
    crosses_baseline_sign = as.logical(crosses_baseline_sign),
    significant_at_level = as.logical(significant_at_level),
    error = rep(as.character(error_message), length(term)),
    stringsAsFactors = FALSE
  )
}

.error_sensitivity_rows <- function(baseline_ref, delta, method, error_message) {
  out <- baseline_ref
  out$delta <- as.numeric(delta)
  out$method <- as.character(method)
  out$estimate <- NA_real_
  out$conf.low <- NA_real_
  out$conf.high <- NA_real_
  out$conf_low <- NA_real_
  out$conf_high <- NA_real_
  out$contains_zero <- NA
  out$se <- NA_real_
  out$theta_min <- if (identical(method, "uci")) -delta else NA_real_
  out$theta_max <- if (identical(method, "uci")) delta else NA_real_
  out$crosses_baseline_sign <- NA
  out$significant_at_level <- NA
  out$error <- rep(as.character(error_message), nrow(out))
  out
}

.compute_tipping_points <- function(path) {
  terms <- unique(path$term)
  tipping <- stats::setNames(rep(NA_real_, length(terms)), terms)
  messages <- stats::setNames(rep("", length(terms)), terms)

  for (term_i in terms) {
    rows_i <- path[path$term == term_i, , drop = FALSE]
    rows_i <- rows_i[order(rows_i$delta), , drop = FALSE]

    baseline_contains_zero <- with(
      rows_i[1, , drop = FALSE],
      is.finite(baseline_conf_low) && is.finite(baseline_conf_high) &&
        baseline_conf_low <= 0 && baseline_conf_high >= 0
    )

    if (isTRUE(baseline_contains_zero)) {
      tipping[[term_i]] <- 0
      messages[[term_i]] <- "Baseline interval already includes zero."
      next
    }

    cross_idx <- which(isTRUE(rows_i$contains_zero) | rows_i$contains_zero %in% TRUE)
    if (!length(cross_idx)) {
      tipping[[term_i]] <- NA_real_
      messages[[term_i]] <- "No zero crossing occurred on the supplied delta grid."
      next
    }

    tipping[[term_i]] <- min(rows_i$delta[cross_idx], na.rm = TRUE)
  }

  list(values = tipping, messages = messages)
}

# Exact tipping points from the prepared path design --------------------------
# Uses the same direct-effect regressor, scaling, covariance, and level as the
# path, and solves for the smallest delta whose interval includes zero.
.path_exact_tipping <- function(prepared, method, dots) {
  level <- .validate_level(dots$grid$level)
  X <- prepared$X
  Z <- prepared$Z
  if (isTRUE(prepared$bpe_diagnostics$not_applicable)) {
    # BPE not applicable: no tipping point, as no interval is reported
    return(stats::setNames(rep(NA_real_, ncol(X)), colnames(X)))
  }
  state <- prepared$violation_pattern_state
  g1 <- NULL
  Omega1 <- NULL

  if (!is.null(state)) {
    # One patterned direct effect per excluded instrument, each bounded by
    # delta (UCI) or with prior SD delta (LTZ)
    G <- as.matrix(state$direct_effect)
    g1 <- rep(1, ncol(G))
    Omega1 <- diag(1, ncol(G))
    terms <- prepared$uci_terms
  } else if (identical(method, "uci")) {
    de <- .uci_direct_effect(prepared, dots$grid %||% list())
    if (isTRUE(de$no_excluded)) {
      return(NULL)
    }
    G <- de$G
    g1 <- 1 / de$scale
    terms <- prepared$uci_terms
  } else {
    excluded <- setdiff(colnames(Z), c(colnames(X), "(Intercept)"))
    if (!length(excluded)) {
      return(NULL)
    }
    G <- Z
    scale <- .instrument_scale(excluded, prepared$residualized_instrument_sd, prepared$scale_instrument)
    Omega1 <- matrix(0, ncol(Z), ncol(Z), dimnames = list(colnames(Z), colnames(Z)))
    Omega1[excluded, excluded] <- diag(1 / scale^2, nrow = length(excluded))
    terms <- NULL
  }

  terms <- terms %||% .iv_sensitivity_terms(
    y = prepared$y, X = X, Z = Z, G = G,
    vcov = prepared$vcov,
    cluster_id = prepared$cluster_id,
    prepared_design = prepared$iv_design,
    df_fe = prepared$df_fe %||% 0
  )
  .exact_tipping_points(terms, method = method, level = level, g1 = g1, Omega1 = Omega1,
                        coef_names = colnames(X))
}

.exact_tipping_messages <- function(values) {
  msg <- stats::setNames(rep("", length(values)), names(values))
  msg[values == 0] <- "Baseline interval already includes zero."
  msg[is.infinite(values)] <- "The direct effect does not move this coefficient."
  msg
}

# Residual SD of the outcome after fixed effects and exogenous controls --------
# The scale for reporting delta as a share of the outcome's residual variation.
.residual_outcome_sd <- function(prepared, fe_present) {
  W <- prepared$W
  if (!is.null(prepared$bpe_joint)) {
    # The joint BPE model carries the instrument as a control; leave it out.
    W <- W[, setdiff(colnames(W), prepared$bpe_joint$z_name), drop = FALSE]
  }
  y_resid <- .bpe_residualize_vector(prepared$y, W_sub = W, fe_present = fe_present)
  stats::sd(as.numeric(y_resid))
}

#' Sensitivity Path over Delta Grid
#'
#' Runs `spliv()` repeatedly over a user-supplied `delta_grid` and returns a
#' tidy sensitivity-path object. This is the recommended workflow for patterned
#' or uniform sensitivity analysis: users should usually report how intervals
#' change over a range of `delta` values rather than selecting one arbitrary
#' sensitivity level.
#'
#' @param formula IV formula `y ~ X | Z`.
#' @param data Data frame.
#' @param method One of `"uci"` or `"ltz"`. To trace the BPE transport
#'   assumption, pass `bpe_design` (and optionally `violation_pattern`) through
#'   `...`; `delta` then bounds how much larger the direct effect may be outside
#'   the BPE subset than inside it.
#' @param delta_grid Non-negative sensitivity grid. For UCI, each value `d`
#'   implies theta bounds `[-d, +d]`.
#' @param violation_pattern Optional `spliv_pattern()` object. If omitted, the
#'   path uses a uniform direct-effect pattern.
#' @param stop_on_error Logical; if `TRUE` (default), stop on the first failed
#'   fit. If `FALSE`, record `NA` rows and store the error message in the
#'   returned `error` column.
#' @param ... Additional named arguments passed through to `spliv()`, such as
#'   `fe`, `vcov`, `cluster`, `scale_instrument`, or `grid = list(level = 0.95)`.
#'
#' @return A data frame with class `c("spliv_sensitivity_path", "data.frame")`.
#'   The returned object includes path columns such as `delta`, `method`,
#'   `estimate`, `conf.low`, `conf.high`, `contains_zero`,
#'   `effective_weight`, and pattern metadata, plus attributes containing the
#'   original call, the supplied grid, grid and exact tipping points (see
#'   [spliv_tipping_point()]), and `residual_outcome_sd`, the standard
#'   deviation of the outcome after fixed effects and exogenous controls, for
#'   reporting `delta` as a share of the outcome's residual variation. The
#'   columns `conf_low` and `conf_high` duplicate `conf.low` and `conf.high`
#'   and will be removed in the next release.
#' @examples
#' set.seed(5)
#' d <- data.frame(y = rnorm(80), x = rnorm(80), z = rnorm(80))
#' p <- spliv_sensitivity_path(y ~ x | z, d, method = "uci",
#'   delta_grid = c(0, 0.1), vcov = "hc1")
#' head(p)
#' @export
spliv_sensitivity_path <- function(formula,
                                   data,
                                   method = c("uci", "ltz"),
                                   delta_grid = seq(0, 0.20, by = 0.01),
                                   violation_pattern = NULL,
                                   stop_on_error = TRUE,
                                   ...) {
  method <- if (missing(method)) "uci" else match.arg(tolower(method), c("uci", "ltz", "bpe"))
  if (identical(method, "bpe")) {
    stop(
      "`spliv_sensitivity_path()` supports LTZ and UCI only. To trace the BPE transport assumption, ",
      "use `method = \"uci\"` or `\"ltz\"` and pass `bpe_design`."
    )
  }
  if (!is.logical(stop_on_error) || length(stop_on_error) != 1 || is.na(stop_on_error)) {
    stop("`stop_on_error` must be TRUE or FALSE.")
  }

  delta_grid <- .validate_sensitivity_delta_grid(delta_grid)
  dots <- list(...)
  .check_sensitivity_path_dots(dots)

  prepared <- tryCatch(
    .prepare_sensitivity_path_design(
      formula = formula,
      data = data,
      method = method,
      violation_pattern = violation_pattern,
      dots = dots
    ),
    error = function(e) e
  )
  if (inherits(prepared, "error")) {
    stop("Failed to fit the baseline sensitivity model at delta = 0: ", conditionMessage(prepared), call. = FALSE)
  }
  # UCI: the closed-form terms do not depend on delta, so compute them once
  if (identical(method, "uci") && !isTRUE(prepared$bpe_diagnostics$not_applicable)) {
    de <- tryCatch(.uci_direct_effect(prepared, dots$grid %||% list()), error = function(e) NULL)
    if (!is.null(de)) {
      prepared$uci_terms <- .iv_sensitivity_terms(
        y = prepared$y, X = prepared$X, Z = prepared$Z, G = de$G,
        vcov = prepared$vcov, cluster_id = prepared$cluster_id,
        prepared_design = prepared$iv_design, df_fe = prepared$df_fe %||% 0
      )
    }
  }

  baseline_fit <- tryCatch(
    .fit_for_sensitivity_delta(
      formula = formula,
      data = data,
      method = method,
      delta = 0,
      violation_pattern = violation_pattern,
      dots = dots,
      prepared = prepared
    ),
    error = function(e) e
  )
  if (inherits(baseline_fit, "error")) {
    stop("Failed to fit the baseline sensitivity model at delta = 0: ", conditionMessage(baseline_fit), call. = FALSE)
  }

  baseline_rows <- .baseline_reference_rows(baseline_fit, method = method)

  out_list <- vector("list", length(delta_grid))
  zero_tol <- sqrt(.Machine$double.eps)
  for (i in seq_along(delta_grid)) {
    delta_i <- delta_grid[[i]]
    fit_i <- if (abs(delta_i) < zero_tol) {
      baseline_fit
    } else {
      tryCatch(
        .fit_for_sensitivity_delta(
          formula = formula,
          data = data,
          method = method,
          delta = delta_i,
          violation_pattern = violation_pattern,
          dots = dots,
          prepared = prepared
        ),
        error = function(e) e
      )
    }

    if (inherits(fit_i, "error")) {
      if (isTRUE(stop_on_error)) {
        stop(
          "Sensitivity path fit failed at delta = ", format(delta_i),
          ": ", conditionMessage(fit_i),
          call. = FALSE
        )
      }
      out_list[[i]] <- .error_sensitivity_rows(
        baseline_ref = baseline_rows,
        delta = delta_i,
        method = method,
        error_message = conditionMessage(fit_i)
      )
      next
    }

    out_list[[i]] <- .extract_sensitivity_rows(
      fit = fit_i,
      delta = delta_i,
      method = method,
      baseline_ref = baseline_rows,
      error_message = if (length(fit_i$errors)) paste(fit_i$errors, collapse = "; ") else NA_character_
    )
  }

  out <- do.call(rbind, out_list)
  rownames(out) <- NULL
  class(out) <- c("spliv_sensitivity_path", "data.frame")

  tipping <- .compute_tipping_points(out)
  exact <- tryCatch(.path_exact_tipping(prepared, method, dots), error = function(e) NULL)
  attr(out, "call") <- match.call(expand.dots = FALSE)
  attr(out, "delta_grid") <- delta_grid
  attr(out, "method") <- method
  attr(out, "pattern") <- violation_pattern
  attr(out, "tipping_point") <- tipping$values
  attr(out, "tipping_point_message") <- tipping$messages
  attr(out, "tipping_point_exact") <- exact
  attr(out, "tipping_point_exact_message") <- if (is.null(exact)) NULL else .exact_tipping_messages(exact)
  attr(out, "residual_outcome_sd") <- tryCatch(
    .residual_outcome_sd(prepared, fe_present = !is.null(dots$fe)),
    error = function(e) NA_real_
  )
  out
}

#' Extract Tipping-Point Delta from a Sensitivity Path
#'
#' Returns, for each term, the smallest `delta` at which the interval includes
#' zero.
#'
#' The exact tipping point is solved from the baseline fit. For UCI, the
#' clustered or robust variance at a fixed direct effect is a quadratic in that
#' effect, so the union of intervals over `[-delta, delta]` is attained at the
#' endpoints and the tipping point solves a scalar equation. For LTZ with a
#' zero-mean prior, the tipping point has the closed form
#' \eqn{\sqrt{(\hat\beta / z)^2 - SE^2} / |a|}, where \eqn{a} is the shift in
#' \eqn{\hat\beta} per unit of `delta`. The grid tipping point is the first
#' value of the supplied `delta_grid` whose interval includes zero; it rounds
#' the exact value up to the grid.
#'
#' @param x A `spliv_sensitivity_path` object.
#' @param type `"exact"` (default) or `"grid"`.
#'
#' @return Named numeric vector of tipping-point values, in the units of
#'   `delta`. `0` means the baseline interval already includes zero; `Inf`
#'   (exact) means the direct effect does not move the coefficient; `NA` (grid)
#'   means no zero crossing on the supplied grid. A `message` attribute explains
#'   these cases. Divide by `attr(x, "residual_outcome_sd")` to express the
#'   tipping point as a share of the outcome's residual standard deviation.
#' @examples
#' set.seed(6)
#' d <- data.frame(y = rnorm(80), x = rnorm(80), z = rnorm(80))
#' p <- spliv_sensitivity_path(y ~ x | z, d, method = "uci", delta_grid = c(0, 0.1))
#' spliv_tipping_point(p)
#' spliv_tipping_point(p, type = "grid")
#' @export
spliv_tipping_point <- function(x, type = c("exact", "grid")) {
  if (!inherits(x, "spliv_sensitivity_path")) {
    stop("`x` must inherit from class `spliv_sensitivity_path`.")
  }
  type <- match.arg(type)
  if (identical(type, "exact")) {
    out <- attr(x, "tipping_point_exact")
    if (!is.null(out)) {
      attr(out, "message") <- attr(x, "tipping_point_exact_message")
      return(out)
    }
    warning("Exact tipping points are not available for this path; returning grid values.", call. = FALSE)
  }
  out <- attr(x, "tipping_point")
  attr(out, "message") <- attr(x, "tipping_point_message")
  out
}

.plot_spliv_sensitivity_path <- function(x,
                                         term = NULL,
                                         ylab = "Effect (beta)",
                                         main = NULL,
                                         ...) {
  if (!inherits(x, "spliv_sensitivity_path")) {
    stop("`x` must inherit from class `spliv_sensitivity_path`.")
  }

  terms <- unique(x$term)
  if (is.null(term)) {
    term <- terms[[1]]
    if (length(terms) > 1) {
      warning("Multiple terms are present; plotting the first term `", term, "`.")
    }
  }
  if (!term %in% terms) {
    stop("Requested `term` was not found in the sensitivity path object.")
  }

  dat <- x[x$term == term, , drop = FALSE]
  dat <- dat[order(dat$delta), , drop = FALSE]
  if (is.null(main)) {
    main <- paste0("Sensitivity path: ", term)
  }

  ylim <- range(c(dat$conf_low, dat$conf_high, dat$estimate), na.rm = TRUE)
  graphics::plot(
    dat$delta,
    dat$conf_high,
    type = "n",
    xlab = expression(delta),
    ylab = ylab,
    main = main,
    ylim = ylim,
    ...
  )

  graphics::polygon(
    c(dat$delta, rev(dat$delta)),
    c(dat$conf_low, rev(dat$conf_high)),
    border = NA,
    col = grDevices::adjustcolor("grey60", alpha.f = 0.35)
  )
  graphics::lines(dat$delta, dat$conf_low, lty = 2)
  graphics::lines(dat$delta, dat$conf_high, lty = 2)
  if (any(is.finite(dat$estimate))) {
    graphics::lines(dat$delta, dat$estimate, lwd = 2)
  }
  graphics::abline(h = 0, lty = 3)
  invisible(x)
}

#' Plot Patterned Sensitivity Output or a Fitted Object
#'
#' Deprecated in spliv 0.3.0 and scheduled for removal in the next release. Use `plot()` on a fit or sensitivity path instead.
#'
#' @param df_plot Data frame returned by a sensitivity helper or a `spliv_fit` object.
#' @param term Optional term to plot when `df_plot` is a sensitivity-path
#'   object. If omitted, the first term is plotted (with a warning for multiple
#'   terms).
#' @param ylab Y-axis label.
#' @param main Plot title.
#' @param ... Additional graphics arguments forwarded to the sensitivity-path
#'   plotting method; ignored for fitted objects and ordinary data frames.
#'
#' @return Invisibly returns the plotted input.
#' @examples
#' set.seed(7)
#' d <- data.frame(y = rnorm(80), x = rnorm(80), z = rnorm(80))
#' p <- spliv_sensitivity_path(y ~ x | z, d, method = "uci", delta_grid = c(0, 0.1))
#' plot_sp_sensitivity(p, term = "x")
#' @export
plot_sp_sensitivity <- function(df_plot,
                                    term = NULL,
                                    ylab = "Effect (beta)",
                                    main = "Plausibly Exogenous IV Sensitivity",
                                    ...) {
  .spliv_deprecated("plot_sp_sensitivity()", '`plot()`')
  if (inherits(df_plot, "spliv_sensitivity_path")) {
    .plot_spliv_sensitivity_path(
      x = df_plot,
      term = term,
      ylab = ylab,
      main = main,
      ...
    )
    return(invisible(df_plot))
  }

  if (inherits(df_plot, "spliv_fit") || inherits(df_plot, "plausexog_fit")) {
    est <- df_plot$estimates
    x <- seq_len(nrow(est))
    point <- est$estimate %||% rep(NA_real_, nrow(est))
    if (!any(is.finite(point)) && all(c("conf.low", "conf.high") %in% names(est))) {
      point <- (est$conf.low + est$conf.high) / 2
    }
    finite_limits <- c(point, est$conf.low %||% numeric(0), est$conf.high %||% numeric(0))
    finite_limits <- finite_limits[is.finite(finite_limits)]
    if (!length(finite_limits)) {
      stop("The fitted object contains no finite estimates or confidence limits to plot.")
    }
    graphics::plot(
      x,
      point,
      xaxt = "n",
      xlab = "Term",
      ylab = ylab,
      main = main,
      ylim = range(finite_limits),
      pch = 19
    )
    graphics::axis(1, at = x, labels = est$term, las = 2, cex.axis = 0.7)
    if (all(c("conf.low", "conf.high") %in% names(est))) {
      for (i in x) {
        graphics::lines(c(i, i), c(est$conf.low[i], est$conf.high[i]))
      }
    }
    return(invisible(df_plot))
  }

  if (requireNamespace("ggplot2", quietly = TRUE)) {
    gg <- ggplot2::ggplot(df_plot, ggplot2::aes(x = delta, group = method)) +
      ggplot2::geom_line(ggplot2::aes(y = conf.low, linetype = method)) +
      ggplot2::geom_line(ggplot2::aes(y = conf.high, linetype = method)) +
      ggplot2::labs(x = expression(delta), y = ylab, title = main, linetype = "Method") +
      ggplot2::theme_minimal()
    if ("estimate" %in% names(df_plot) && any(!is.na(df_plot$estimate))) {
      gg <- gg + ggplot2::geom_line(ggplot2::aes(y = estimate, linetype = method), alpha = 0.6)
    }
    print(gg)
    return(invisible(df_plot))
  }

  methods <- unique(df_plot$method)
  first <- methods[1]
  d1 <- df_plot[df_plot$method == first, , drop = FALSE]
  graphics::plot(
    d1$delta,
    d1$conf.high,
    type = "n",
    xlab = "delta",
    ylab = ylab,
    main = main,
    ylim = range(df_plot$conf.low, df_plot$conf.high, na.rm = TRUE)
  )
  graphics::lines(d1$delta, d1$conf.low)
  graphics::lines(d1$delta, d1$conf.high)
  if ("estimate" %in% names(df_plot) && any(!is.na(d1$estimate))) {
    graphics::lines(d1$delta, d1$estimate)
  }
  if (length(methods) > 1) {
    for (m in methods[-1]) {
      dm <- df_plot[df_plot$method == m, , drop = FALSE]
      graphics::lines(dm$delta, dm$conf.low, lty = 2)
      graphics::lines(dm$delta, dm$conf.high, lty = 2)
      if ("estimate" %in% names(df_plot) && any(!is.na(dm$estimate))) {
        graphics::lines(dm$delta, dm$estimate, lty = 3)
      }
    }
    graphics::legend("topright", legend = methods, lty = 1:length(methods), bty = "n")
  }

  invisible(df_plot)
}

#' @export
plot.spliv_fit <- function(x, ...) {
  plot_sp_sensitivity(x, ...)
}

#' @export
plot.spliv_sensitivity_path <- function(x,
                                        term = NULL,
                                        ylab = "Effect (beta)",
                                        main = "SPLIV Sensitivity Path",
                                        ...) {
  .plot_spliv_sensitivity_path(
    x = x,
    term = term,
    ylab = ylab,
    main = main,
    ...
  )
}
