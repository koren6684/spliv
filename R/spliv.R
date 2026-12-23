.get_cluster_id <- function(cluster, data_cc) {
  if (is.null(cluster)) {
    return(NULL)
  }
  if (inherits(cluster, "formula")) {
    mf <- stats::model.frame(cluster, data = data_cc, na.action = stats::na.pass)
    if (ncol(mf) != 1) {
      stop("cluster formula must resolve to exactly one variable, e.g. ~ gid")
    }
    return(mf[[1]])
  }
  if (length(cluster) != nrow(data_cc)) {
    stop("cluster vector length must match number of complete-case rows used in estimation.")
  }
  cluster
}

.build_W_from_XZ <- function(X, Z) {
  x_names <- colnames(X)
  z_names <- colnames(Z)
  common <- intersect(x_names, z_names)
  common <- setdiff(common, "(Intercept)")
  if (length(common) == 0) {
    return(matrix(0, nrow = nrow(X), ncol = 0))
  }
  X[, common, drop = FALSE]
}

.default_uci_inst <- function(X, Z) {
  z_names <- colnames(Z)
  x_names <- colnames(X)
  cand <- setdiff(z_names, c(x_names, "(Intercept)"))
  if (length(cand) == 0) {
    cand <- setdiff(z_names, "(Intercept)")
  }
  cand[1]
}

.first_stage_target <- function(X, Z) {
  x_names <- setdiff(colnames(X), "(Intercept)")
  z_names <- setdiff(colnames(Z), "(Intercept)")
  cand <- setdiff(x_names, z_names)
  if (length(cand) > 0) {
    return(cand[1])
  }
  if (length(x_names) == 0) {
    stop("Could not determine a first-stage target from X.")
  }
  x_names[1]
}

.make_na_ltz_table <- function(coef_names) {
  data.frame(
    term = coef_names,
    estimate = NA_real_,
    std.error = NA_real_,
    conf.low = NA_real_,
    conf.high = NA_real_,
    row.names = NULL
  )
}

.make_not_applicable_fit <- function(call,
                                     formula,
                                     fe,
                                     fe_engine,
                                     vcov,
                                     cluster,
                                     method_out,
                                     method_core,
                                     coef_names,
                                     prior,
                                     grid,
                                     bpe_diag,
                                     msg,
                                     y,
                                     X,
                                     Z,
                                     W,
                                     cluster_id,
                                     scale_instrument,
                                     residualized_instrument_sd) {
  k <- length(coef_names)
  fit <- list(
    call = call,
    formula = formula,
    fe = fe,
    fe_engine = if (is.null(fe)) NULL else fe_engine,
    vcov = vcov,
    cluster = cluster,
    method = method_out,
    method_core = method_core,
    estimates = .make_na_ltz_table(coef_names),
    beta_hat = rep(NA_real_, k),
    beta_iv = rep(NA_real_, k),
    vcov_beta = matrix(NA_real_, k, k),
    prior = prior,
    mu_used = prior$mu %||% NULL,
    Omega_used = prior$Omega %||% NULL,
    A = NULL,
    A_mu = NULL,
    beta_shift = NULL,
    grid = grid,
    bpe = TRUE,
    diag = list(bpe = bpe_diag),
    bpe_diagnostics = bpe_diag,
    scale_instrument = scale_instrument,
    residualized_instrument_sd = residualized_instrument_sd,
    errors = msg,
    warnings = character(0),
    internals = list(y = y, X = X, Z = Z, W = W, cluster_id = cluster_id)
  )
  class(fit) <- "spliv_fit"
  fit
}

.instrument_residual_sds <- function(X, Z, W, fe_present) {
  inst_names <- setdiff(colnames(Z), c(colnames(X), "(Intercept)"))
  if (length(inst_names) == 0) {
    inst_names <- setdiff(colnames(Z), "(Intercept)")
  }
  if (length(inst_names) == 0) {
    return(setNames(numeric(0), character(0)))
  }

  out <- vapply(
    inst_names,
    function(z_name) {
      .bpe_residualized_sd(
        Z_sub = Z,
        W_sub = W,
        z_name = z_name,
        fe_present = fe_present
      )
    },
    numeric(1)
  )
  setNames(as.numeric(out), inst_names)
}

.delta_bounds_from_scale <- function(delta, inst, residualized_instrument_sd, scale_instrument) {
  p <- length(inst)
  if (length(delta) == 1) {
    delta <- rep(delta, p)
  }
  if (length(delta) != p) {
    stop("`grid$delta` must be scalar or have one value per varied instrument.")
  }
  delta <- as.numeric(delta)
  if (any(!is.finite(delta)) || any(delta < 0)) {
    stop("`grid$delta` must contain non-negative finite values.")
  }

  if (identical(scale_instrument, "none")) {
    gamma_abs <- delta
  } else {
    sd_inst <- residualized_instrument_sd[inst]
    if (any(!is.finite(sd_inst)) || any(sd_inst <= 0)) {
      stop(
        "Residualized instrument SD is required and must be positive when `scale_instrument = 'residual_sd'`."
      )
    }
    gamma_abs <- delta / sd_inst
  }

  list(gmin = -gamma_abs, gmax = gamma_abs)
}

#' Create a Patterned Exclusion-Violation Object
#'
#' Creates a researcher-specified direct-effect pattern for patterned
#' sensitivity analysis. The pattern determines where direct effects of the
#' instrument are expected to be larger or smaller in the estimation sample.
#'
#' @param name Short pattern name.
#' @param pattern Pattern specification. Accepts a one-sided formula, a
#'   `function(data)`, a numeric vector of length `nrow(data)`, a logical vector
#'   of length `nrow(data)`, or a character string naming a numeric or logical
#'   column in `data`.
#' @param rationale Substantive justification for the proposed pattern.
#' @param variables_used Optional character vector describing the variables used
#'   to define the pattern.
#' @param pattern_type Optional short label such as `"theory_defined"` or
#'   `"design_based"`.
#' @param normalize How the pattern is scaled before it multiplies the
#'   direct-effect coefficient. One of:
#'   * `"mean_abs"` (default): divide by the mean absolute value, so `delta`
#'     is the average direct effect across the estimation sample.
#'   * `"max_abs"`: divide by the largest absolute value, so `delta` is the
#'     direct effect where the pattern peaks. This was the default before
#'     spliv 0.3.0.
#'   * `"sd"`: divide by the sample standard deviation.
#'   * `"effective"`: rescale so the pattern's effective weight is 1, so `delta`
#'     moves the estimate as much as a uniform direct effect of `delta` would.
#'     Requires the model, so it is applied inside [spliv()] and
#'     [spliv_sensitivity_path()], not by [spliv_eval_pattern()].
#'   * `"none"`: use the supplied values as they are.
#'
#'   Fits report the pattern's effective weight: the instrument-variation-
#'   weighted mean of the scaled pattern, \eqn{w = \sum_i \tilde z_i^2 d_i /
#'   \sum_i \tilde z_i^2}, where \eqn{\tilde z} is the instrument residualized
#'   on fixed effects and controls. With one instrument, a patterned direct
#'   effect of `delta` moves the treatment estimate as much as a uniform direct
#'   effect of `w * delta`, so patterned and uniform tipping points differ by
#'   roughly a factor of `1 / w`.
#' @param center Logical; if `TRUE`, subtracts the estimation-sample mean before
#'   normalization.
#' @param pre_specified Logical indicator for whether the pattern was chosen
#'   before examining outcome results.
#' @param notes Optional free-form notes.
#'
#' @return An object of class `"spliv_pattern"`.
#' @examples
#' p <- spliv_pattern(
#'   name = "Exposure", pattern = ~ exposure,
#'   rationale = "The alternative channel follows exposure.",
#'   variables_used = "exposure", pattern_type = "theory_defined"
#' )
#' p$name
#' @export
spliv_pattern <- function(name,
                          pattern,
                          rationale,
                          variables_used = NULL,
                          pattern_type = NULL,
                          normalize = c("mean_abs", "max_abs", "sd", "effective", "none"),
                          center = FALSE,
                          pre_specified = TRUE,
                          notes = NULL) {
  if (!is.character(name) || length(name) != 1 || !nzchar(trimws(name))) {
    stop("`name` must be a non-empty character scalar.")
  }
  if (missing(pattern)) {
    stop("`pattern` must be supplied.")
  }
  if (!is.character(rationale) || length(rationale) != 1 || !nzchar(trimws(rationale))) {
    stop("`rationale` must be a non-empty character scalar.")
  }
  if (!is.logical(center) || length(center) != 1 || is.na(center)) {
    stop("`center` must be TRUE or FALSE.")
  }
  if (!is.logical(pre_specified) || length(pre_specified) != 1 || is.na(pre_specified)) {
    stop("`pre_specified` must be TRUE or FALSE.")
  }

  normalize <- match.arg(normalize)
  pattern_kind <- .spliv_pattern_kind(pattern)
  if (is.null(variables_used)) {
    variables_used <- .spliv_pattern_infer_variables(pattern, pattern_kind = pattern_kind)
  }
  if (!is.null(variables_used)) {
    variables_used <- unique(as.character(variables_used))
    variables_used <- variables_used[nzchar(trimws(variables_used))]
    if (!length(variables_used)) {
      variables_used <- NULL
    }
  }

  out <- list(
    name = trimws(name),
    pattern = pattern,
    rationale = rationale,
    variables_used = variables_used,
    pattern_type = pattern_type,
    normalize = normalize,
    center = center,
    pre_specified = pre_specified,
    notes = notes,
    pattern_kind = pattern_kind,
    created_at = Sys.time(),
    call = match.call()
  )
  class(out) <- "spliv_pattern"
  out
}

.spliv_pattern_kind <- function(pattern) {
  if (inherits(pattern, "formula")) {
    if (length(pattern) != 2) {
      stop("`pattern` formulas must be one-sided, e.g. `~ treatment_channel_exposure`.")
    }
    return("formula")
  }
  if (is.function(pattern)) {
    return("function")
  }
  if (is.numeric(pattern)) {
    return("numeric")
  }
  if (is.logical(pattern)) {
    return("logical")
  }
  if (is.character(pattern) && length(pattern) == 1 && nzchar(trimws(pattern))) {
    return("column")
  }
  stop(
    "`pattern` must be a one-sided formula, a function(data), a numeric vector, ",
    "a logical vector, or a character string naming a numeric/logical column."
  )
}

.spliv_pattern_infer_variables <- function(pattern, pattern_kind = .spliv_pattern_kind(pattern)) {
  if (identical(pattern_kind, "formula")) {
    return(all.vars(pattern))
  }
  if (identical(pattern_kind, "column")) {
    return(as.character(pattern))
  }
  NULL
}

.spliv_pattern_variables <- function(pattern) {
  vars <- pattern$variables_used %||% .spliv_pattern_infer_variables(
    pattern$pattern,
    pattern_kind = pattern$pattern_kind
  )
  if (is.null(vars)) {
    return(character(0))
  }
  unique(as.character(vars))
}

.spliv_eval_formula_pattern <- function(formula, data) {
  # Look up names outside `data` where the formula was written, as model.frame() does
  eval(formula[[2L]], envir = data, enclos = environment(formula) %||% parent.frame())
}

.spliv_eval_function_pattern <- function(fun, data) {
  fun(data)
}

.spliv_eval_column_pattern <- function(col_name, data) {
  if (!col_name %in% names(data)) {
    stop("Pattern column `", col_name, "` was not found in `data`.")
  }
  data[[col_name]]
}

.spliv_pattern_summary <- function(x) {
  x <- as.numeric(x)
  list(
    n = length(x),
    mean = mean(x),
    sd = if (length(x) <= 1) 0 else stats::sd(x),
    min = min(x),
    max = max(x)
  )
}

.spliv_eval_pattern_sample <- function(pattern, data, sample_idx = NULL) {
  if (!inherits(pattern, "spliv_pattern")) {
    stop("`pattern` must inherit from class `spliv_pattern`.")
  }
  if (!is.data.frame(data)) {
    stop("`data` must be a data frame.")
  }
  if (is.null(sample_idx)) {
    sample_idx <- rep(TRUE, nrow(data))
  }
  if (!is.logical(sample_idx) || length(sample_idx) != nrow(data)) {
    stop("`sample_idx` must be a logical vector of length `nrow(data)`.")
  }
  if (!any(sample_idx)) {
    stop("`sample_idx` selects no observations.")
  }

  raw_full <- tryCatch(
    {
      if (identical(pattern$pattern_kind, "formula")) {
        .spliv_eval_formula_pattern(pattern$pattern, data)
      } else if (identical(pattern$pattern_kind, "function")) {
        .spliv_eval_function_pattern(pattern$pattern, data)
      } else if (identical(pattern$pattern_kind, "numeric")) {
        pattern$pattern
      } else if (identical(pattern$pattern_kind, "logical")) {
        pattern$pattern
      } else if (identical(pattern$pattern_kind, "column")) {
        .spliv_eval_column_pattern(pattern$pattern, data)
      } else {
        stop("Unsupported pattern kind: ", pattern$pattern_kind)
      }
    },
    error = function(e) {
      stop("Failed to evaluate violation pattern `", pattern$name, "`: ", conditionMessage(e), call. = FALSE)
    }
  )

  allow_scalar_recycle <- identical(pattern$pattern_kind, "formula") || identical(pattern$pattern_kind, "function")
  if (length(raw_full) == 1 && allow_scalar_recycle) {
    raw_full <- rep(raw_full, nrow(data))
  }
  if (length(raw_full) != nrow(data)) {
    stop(
      "Violation pattern `", pattern$name, "` returned length ", length(raw_full),
      " but `data` has ", nrow(data), " rows."
    )
  }
  if (!(is.numeric(raw_full) || is.logical(raw_full))) {
    stop("Violation pattern `", pattern$name, "` must evaluate to a numeric or logical vector.")
  }

  raw_full <- if (is.logical(raw_full)) as.numeric(raw_full) else as.numeric(raw_full)
  raw_sample <- raw_full[sample_idx]

  if (all(is.na(raw_sample))) {
    stop("Violation pattern `", pattern$name, "` evaluated to all `NA` on the estimation sample.")
  }
  if (any(is.na(raw_sample))) {
    stop("Violation pattern `", pattern$name, "` contains `NA` values on the estimation sample.")
  }
  if (any(is.infinite(raw_sample))) {
    stop("Violation pattern `", pattern$name, "` contains infinite values on the estimation sample.")
  }
  if (all(raw_sample == 0)) {
    stop("Violation pattern `", pattern$name, "` is all zero on the estimation sample.")
  }

  work_sample <- raw_sample
  if (isTRUE(pattern$center)) {
    work_sample <- work_sample - mean(work_sample)
  }
  if (all(work_sample == 0)) {
    stop("Violation pattern `", pattern$name, "` becomes all zero after centering on the estimation sample.")
  }

  warnings <- character(0)
  scale_factor <- 1
  # "effective" starts from max_abs; .prepare_violation_pattern() then rescales
  # by the effective weight, which depends on the model's instrument.
  if (pattern$normalize %in% c("max_abs", "effective")) {
    scale_factor <- max(abs(work_sample))
    if (!is.finite(scale_factor) || scale_factor <= 0) {
      stop("Violation pattern `", pattern$name, "` cannot be normalized by `max_abs`.")
    }
  } else if (identical(pattern$normalize, "mean_abs")) {
    scale_factor <- mean(abs(work_sample))
    if (!is.finite(scale_factor) || scale_factor <= 0) {
      stop("Violation pattern `", pattern$name, "` cannot be normalized by `mean_abs`.")
    }
  } else if (identical(pattern$normalize, "sd")) {
    scale_factor <- stats::sd(work_sample)
    if (!is.finite(scale_factor) || scale_factor <= 0) {
      stop("Violation pattern `", pattern$name, "` cannot be normalized by `sd` because the sample SD is zero.")
    }
  } else if (identical(pattern$normalize, "none")) {
    warnings <- c(
      warnings,
      paste0(
        "Violation pattern `", pattern$name, "` uses `normalize = 'none'`; ",
        "theta/delta depends on the supplied pattern scale."
      )
    )
  }

  norm_sample <- if (identical(pattern$normalize, "none")) work_sample else work_sample / scale_factor

  list(
    values = as.numeric(norm_sample),
    raw_values = as.numeric(raw_sample),
    raw_summary = .spliv_pattern_summary(raw_sample),
    normalized_summary = .spliv_pattern_summary(norm_sample),
    warnings = warnings,
    sample_n = length(norm_sample),
    variables_used = .spliv_pattern_variables(pattern)
  )
}

#' Evaluate a Direct-Effect Pattern
#'
#' Evaluates a `spliv_pattern()` object on a data frame and returns a numeric
#' vector after optional centering and normalization.
#'
#' @param pattern A `spliv_pattern()` object.
#' @param data Data frame used for evaluation.
#'
#' @return Numeric vector of length `nrow(data)`.
#' @examples
#' d <- data.frame(exposure = seq(-1, 1, length.out = 5))
#' p <- spliv_pattern("Exposure", ~ exposure,
#'   rationale = "Illustration of a monotone exposure pattern.")
#' spliv_eval_pattern(p, d)
#' @export
spliv_eval_pattern <- function(pattern, data) {
  if (inherits(pattern, "spliv_pattern") && identical(pattern$normalize, "effective")) {
    stop(
      "`normalize = 'effective'` depends on the model's instrument, so it is applied inside ",
      "`spliv()` and `spliv_sensitivity_path()`. Fit the model and read ",
      "`fit$violation_pattern$effective_weight` instead."
    )
  }
  out <- .spliv_eval_pattern_sample(pattern = pattern, data = data, sample_idx = rep(TRUE, nrow(data)))
  structure(
    out$values,
    spliv_pattern_raw_summary = out$raw_summary,
    spliv_pattern_summary = out$normalized_summary,
    spliv_pattern_warnings = out$warnings
  )
}

.spliv_excluded_instruments <- function(X, Z) {
  z_names <- setdiff(colnames(Z), "(Intercept)")
  x_names <- setdiff(colnames(X), "(Intercept)")
  excluded <- setdiff(z_names, x_names)
  if (!length(excluded)) {
    excluded <- z_names
  }
  excluded
}

.spliv_pattern_targets <- function(X, Z) {
  x_names <- setdiff(colnames(X), "(Intercept)")
  z_names <- .spliv_excluded_instruments(X, Z)

  target_x <- setdiff(x_names, setdiff(colnames(Z), "(Intercept)"))
  if (length(target_x) != 1) {
    stop(
      "Patterned sensitivity currently supports one endogenous treatment and one instrument. ",
      "Please fit a model with exactly one endogenous regressor."
    )
  }
  if (length(z_names) != 1) {
    stop(
      "Patterned sensitivity currently supports one endogenous treatment and one instrument. ",
      "Please fit a model with exactly one excluded instrument."
    )
  }

  list(x_name = target_x[[1]], z_name = z_names[[1]])
}

.spliv_pattern_scale_vector <- function(z_vec, z_name, residualized_instrument_sd, scale_instrument) {
  z_vec <- as.numeric(z_vec)
  if (identical(scale_instrument, "none")) {
    return(list(values = z_vec, scale_factor = 1))
  }
  sd_inst <- residualized_instrument_sd[[z_name]]
  if (!is.finite(sd_inst) || sd_inst <= 0) {
    stop(
      "Residualized instrument SD is required and must be positive when `scale_instrument = 'residual_sd'`."
    )
  }
  list(values = z_vec / sd_inst, scale_factor = sd_inst)
}

.coerce_pattern_ltz_prior <- function(prior, delta = NULL) {
  if (!is.null(prior) && !is.null(delta)) {
    stop("Supply either `prior` or `delta` for LTZ patterned sensitivity, not both.")
  }

  if (!is.null(prior)) {
    mu <- prior$mu %||% prior$mu_hat %||% NULL
    Omega <- prior$Omega %||% prior$omega %||% prior$omega_hat %||% NULL
    if (is.null(mu) || is.null(Omega)) {
      stop("Patterned LTZ requires scalar `prior$mu` and `prior$Omega` (or `omega`).")
    }
    mu <- as.numeric(mu)
    if (length(mu) != 1 || !is.finite(mu)) {
      stop("Patterned LTZ currently requires a scalar prior mean for the violation pattern.")
    }
    if (is.numeric(Omega) && length(Omega) == 1) {
      Omega <- matrix(as.numeric(Omega), 1, 1)
    }
    if (!is.matrix(Omega) || any(dim(Omega) != c(1, 1)) || !is.finite(Omega[1, 1]) || Omega[1, 1] < 0) {
      stop("Patterned LTZ currently requires a 1 x 1 non-negative prior covariance for the violation pattern.")
    }
    return(list(mu = mu, Omega = Omega))
  }

  if (is.null(delta)) {
    stop("Patterned LTZ requires either `delta` or a scalar `prior`.")
  }
  delta <- as.numeric(delta)
  if (length(delta) != 1 || !is.finite(delta) || delta < 0) {
    stop("`delta` must be a non-negative finite scalar for patterned LTZ.")
  }
  list(mu = 0, Omega = matrix(delta^2, 1, 1))
}

.scalar_ltz_prior_from_delta <- function(delta, X, Z, residualized_instrument_sd, scale_instrument) {
  delta <- as.numeric(delta)
  if (length(delta) != 1 || !is.finite(delta) || delta < 0) {
    stop("`delta` must be a non-negative finite scalar.")
  }
  excluded <- .spliv_excluded_instruments(X, Z)
  if (length(excluded) != 1) {
    stop(
      "Automatic scalar LTZ sensitivity with `delta` currently requires exactly one excluded instrument. ",
      "Otherwise supply an explicit `prior`."
    )
  }

  scale_sd <- if (identical(scale_instrument, "none")) {
    1
  } else {
    sd_inst <- residualized_instrument_sd[[excluded[[1]]]]
    if (!is.finite(sd_inst) || sd_inst <= 0) {
      stop(
        "Residualized instrument SD is required and must be positive when `scale_instrument = 'residual_sd'`."
      )
    }
    sd_inst
  }

  mu <- setNames(rep(0, ncol(Z)), colnames(Z))
  Omega <- matrix(0, ncol(Z), ncol(Z), dimnames = list(colnames(Z), colnames(Z)))
  Omega[excluded[[1]], excluded[[1]]] <- (delta / scale_sd)^2
  list(mu = mu, Omega = Omega, inst = excluded[[1]])
}

.prepare_violation_pattern <- function(violation_pattern,
                                       data,
                                       sample_idx,
                                       X,
                                       Z,
                                       residualized_instrument_sd,
                                       scale_instrument,
                                       W = NULL,
                                       fe_present = FALSE) {
  if (!inherits(violation_pattern, "spliv_pattern")) {
    stop("`violation_pattern` must inherit from class `spliv_pattern`.")
  }

  targets <- .spliv_pattern_targets(X, Z)
  pattern_eval <- .spliv_eval_pattern_sample(
    pattern = violation_pattern,
    data = data,
    sample_idx = sample_idx
  )

  # The pattern scales the instrument's identifying variation: the instrument
  # residualized on fixed effects and controls. This makes the direct effect
  # invariant to the instrument's location and to how controls enter, and
  # matches the residualization behind `residualized_instrument_sd`.
  z_resid <- .bpe_residualize_vector(
    Z[, targets$z_name, drop = TRUE],
    W_sub = W,
    fe_present = fe_present
  )
  z_scaled <- .spliv_pattern_scale_vector(
    z_vec = z_resid,
    z_name = targets$z_name,
    residualized_instrument_sd = residualized_instrument_sd,
    scale_instrument = scale_instrument
  )

  # Effective weight: the instrument-variation-weighted mean of the pattern.
  # With one instrument, a patterned direct effect of delta moves the treatment
  # estimate as much as a uniform direct effect of w * delta.
  d <- as.numeric(pattern_eval$values)
  z2 <- as.numeric(z_resid)^2
  effective_weight <- sum(z2 * d) / sum(z2)
  effective_scale <- 1
  if (identical(violation_pattern$normalize, "effective")) {
    if (!is.finite(effective_weight) || abs(effective_weight) < sqrt(.Machine$double.eps)) {
      stop(
        "Violation pattern `", violation_pattern$name, "` has an effective weight of zero, ",
        "so it cannot be rescaled with `normalize = 'effective'`."
      )
    }
    effective_scale <- effective_weight
    d <- d / effective_scale
    effective_weight <- 1
    pattern_eval$values <- d
    pattern_eval$normalized_summary <- .spliv_pattern_summary(d)
  }
  if (identical(violation_pattern$normalize, "max_abs") && is.finite(effective_weight) &&
      abs(effective_weight) < 0.2) {
    pattern_eval$warnings <- c(
      pattern_eval$warnings,
      paste0(
        "Violation pattern `", violation_pattern$name, "` has effective weight ",
        format(signif(effective_weight, 3)), ": with `normalize = 'max_abs'`, delta is the ",
        "direct effect where the pattern peaks, and the pattern moves the estimate as much as ",
        "a uniform direct effect of ", format(signif(effective_weight, 3)), " * delta. ",
        "Consider `normalize = 'mean_abs'` or `normalize = 'effective'` when comparing patterns."
      )
    )
  }

  direct_effect <- d * as.numeric(z_scaled$values)
  direct_effect_mat <- matrix(
    direct_effect,
    ncol = 1,
    dimnames = list(NULL, paste0("theta_", targets$z_name, "_pattern"))
  )

  info <- list(
    name = violation_pattern$name,
    rationale = violation_pattern$rationale,
    variables_used = pattern_eval$variables_used,
    pattern_type = violation_pattern$pattern_type,
    normalize = violation_pattern$normalize,
    center = violation_pattern$center,
    pre_specified = violation_pattern$pre_specified,
    notes = violation_pattern$notes,
    sample_n = pattern_eval$sample_n,
    raw_pattern_summary = pattern_eval$raw_summary,
    normalized_pattern_summary = pattern_eval$normalized_summary,
    effective_weight = effective_weight,
    effective_scale = effective_scale,
    direct_effect_regressor_summary = .spliv_pattern_summary(direct_effect),
    delta_theta_interpretation = if (identical(scale_instrument, "residual_sd")) {
      paste(
        "Theta/Delta is the outcome-unit direct effect for a one residual-standard-deviation",
        "shift in the instrument, scaled by the supplied normalized pattern."
      )
    } else {
      paste(
        "Theta/Delta is the outcome-unit direct effect per unit of the instrument column",
        "used in the estimating equations, scaled by the supplied normalized pattern."
      )
    },
    residual_sd_scaling_used = identical(scale_instrument, "residual_sd"),
    instrument = targets$z_name,
    endogenous_treatment = targets$x_name,
    warnings = pattern_eval$warnings
  )

  list(
    direct_effect = direct_effect_mat,
    direct_effect_names = colnames(direct_effect_mat),
    info = info,
    instrument = targets$z_name,
    endogenous_treatment = targets$x_name,
    warnings = pattern_eval$warnings
  )
}

.sensitivity_path_preparation_event <- function(event, enabled) {
  if (!isTRUE(enabled)) {
    return(invisible(NULL))
  }
  hook <- getOption("spliv.sensitivity_path.preparation_hook", NULL)
  if (is.function(hook)) {
    hook(event)
  }
  invisible(NULL)
}

.prepare_spliv_design <- function(formula,
                                  data,
                                  fe = NULL,
                                  fe_engine = c("fixest", "lfe"),
                                  vcov = c("iid", "hc1", "cluster"),
                                  cluster = NULL,
                                  violation_pattern = NULL,
                                  scale_instrument = c("residual_sd", "none"),
                                  bpe_design = NULL,
                                  bpe_nuisance = c("by_subset", "shared"),
                                  bpe_level = 0.95,
                                  bpe_equiv_ratio = 0.2,
                                  bpe_min_n_S = 200,
                                  bpe_min_clusters_S = 30,
                                  bpe_min_varZ_S = 1e-6,
                                  path_method = NULL,
                                  prepare_path_cache = FALSE) {
  fe_engine <- match.arg(fe_engine)
  vcov_spec <- .normalize_vcov(vcov)
  vcov <- vcov_spec$type
  scale_instrument <- match.arg(scale_instrument)
  bpe_nuisance <- match.arg(bpe_nuisance)

  extra_vars <- unique(c(all.vars(fe), all.vars(cluster),
                         if (!is.null(vcov_spec$conley)) .conley_vars(vcov_spec$conley)))
  .sensitivity_path_preparation_event("formula_preparation", prepare_path_cache)
  parsed <- .iv_parse(formula, data, extra_vars = extra_vars)
  .sensitivity_path_preparation_event("complete_case_filtering", prepare_path_cache)

  y <- parsed$y
  X <- parsed$X
  Z <- parsed$Z
  data_cc <- data[parsed$keep, , drop = FALSE]
  fe_used <- fe

  # Joint BPE: rebuild the design with the subset interaction as the excluded
  # instrument and the instrument itself as a control (see R/bpe_joint.R).
  bpe_joint <- NULL
  if (!is.null(bpe_design)) {
    bpe_joint <- .bpe_joint_problem(parsed, data, fe, bpe_design, bpe_nuisance)
    X <- bpe_joint$X
    Z <- bpe_joint$Z
    data_cc <- bpe_joint$data_cc
    fe_used <- bpe_joint$fe
  }

  .sensitivity_path_preparation_event("fixed_effect_residualization", prepare_path_cache && !is.null(fe))
  res <- .residualize_iv_design(y, X, Z, fe = fe_used, fe_engine = fe_engine, data_cc = data_cc)
  y <- res$y
  X <- res$X
  Z <- res$Z
  W <- res$W

  cluster_id <- NULL
  if (identical(vcov, "cluster")) {
    if (is.null(cluster)) {
      stop("vcov='cluster' requires `cluster`.")
    }
    cluster_id <- .get_cluster_id(cluster, data_cc)
    .sensitivity_path_preparation_event("cluster_alignment", prepare_path_cache)
  }
  if (identical(vcov, "conley")) {
    # The prepared Conley kernel uses the cluster slot (see R/conley.R).
    cluster_id <- .conley_kernel(vcov_spec$conley, data_cc)
    .sensitivity_path_preparation_event("cluster_alignment", prepare_path_cache)
  }

  # Fixed effects absorbed by demeaning count as parameters in the iid, HC1
  # and cluster small-sample corrections (fixest's default count).
  df_fe <- if (is.null(fe_used)) 0 else
    .fe_df_count(.build_fe_frame(fe_used, data_cc), vcov = vcov, cluster_id = cluster_id)

  residualized_instrument_sd <- .instrument_residual_sds(
    X = X,
    Z = Z,
    W = W,
    fe_present = !is.null(fe)
  )
  .sensitivity_path_preparation_event("instrument_scaling_preparation", prepare_path_cache)

  violation_pattern_state <- NULL
  violation_pattern_info <- NULL
  warn_msgs <- character(0)
  bpe_diagnostics <- NULL
  if (!is.null(bpe_joint)) {
    # BPE: the direct-effect regressor bounds the transport violation, with or
    # without a pattern, and the diagnostics compare the subsets.
    .sensitivity_path_preparation_event("pattern_preparation", prepare_path_cache)
    violation_pattern_state <- .bpe_transport_state(
      violation_pattern = violation_pattern,
      data = data,
      sample_idx = parsed$keep,
      Z = Z,
      W = W,
      fe_present = !is.null(fe),
      joint = bpe_joint,
      scale_instrument = scale_instrument
    )
    violation_pattern_info <- violation_pattern_state$info
    warn_msgs <- c(warn_msgs, violation_pattern_state$warnings %||% character(0))

    original <- .residualize_iv_design(
      bpe_joint$original$y, bpe_joint$original$X, bpe_joint$original$Z,
      fe = fe, fe_engine = fe_engine, data_cc = bpe_joint$original$data_cc
    )
    df_fe_original <- if (is.null(fe)) 0 else
      .fe_df_count(.build_fe_frame(fe, bpe_joint$original$data_cc), vcov = vcov, cluster_id = cluster_id)
    bpe_diagnostics <- .bpe_joint_diagnostics(
      y = y, X = X, Z = Z, W = W,
      cluster_id = cluster_id,
      vcov = vcov,
      df_fe = df_fe,
      df_fe_original = df_fe_original,
      fe_present = !is.null(fe),
      joint = bpe_joint,
      original_demeaned = original,
      level = bpe_level,
      equiv_ratio = bpe_equiv_ratio,
      min_n_S = bpe_min_n_S,
      min_clusters_S = bpe_min_clusters_S,
      min_varZ_S = bpe_min_varZ_S
    )
    warn_msgs <- c(warn_msgs, bpe_diagnostics$warnings %||% character(0))
    bpe_joint$original <- NULL
  } else if (!is.null(violation_pattern)) {
    .sensitivity_path_preparation_event("pattern_preparation", prepare_path_cache)
    violation_pattern_state <- .prepare_violation_pattern(
      violation_pattern = violation_pattern,
      data = data,
      sample_idx = parsed$keep,
      X = X,
      Z = Z,
      residualized_instrument_sd = residualized_instrument_sd,
      scale_instrument = scale_instrument,
      W = W,
      fe_present = !is.null(fe)
    )
    violation_pattern_info <- violation_pattern_state$info
    warn_msgs <- c(warn_msgs, violation_pattern_state$warnings %||% character(0))
  }

  # The prepared IV design carries the fixed-effect count to every variance
  # computed from this design.
  .sensitivity_path_preparation_event("iv_design_preparation", prepare_path_cache)
  iv_design <- .prepare_iv_2sls_design(
    X = X,
    Z = Z,
    vcov = vcov,
    cluster_id = cluster_id,
    df_fe = df_fe
  )
  ltz_fit <- NULL
  ltz_A <- NULL
  if (isTRUE(prepare_path_cache)) {
    if (identical(path_method, "ltz")) {
      ltz_fit <- .iv_2sls_mats(
        y = y,
        X = X,
        Z = Z,
        vcov = vcov,
        cluster_id = cluster_id,
        prepared_design = iv_design
      )
      direct_effect <- if (is.null(violation_pattern_state)) {
        as.matrix(Z)
      } else {
        as.matrix(violation_pattern_state$direct_effect)
      }
      ltz_A <- .safe_solve(
        ltz_fit$XPZX,
        ltz_fit$XZ %*% ltz_fit$ZZinv %*% crossprod(Z, direct_effect)
      )
    }
  }

  # A Conley covariance that needs repair is reported once per prepared design.
  if (identical(vcov, "conley")) {
    fit_conley <- ltz_fit %||% .iv_2sls_mats(y, X, Z, vcov = vcov, cluster_id = cluster_id,
                                             prepared_design = iv_design)
    if (isTRUE(fit_conley$psd_repaired)) {
      warning(.conley_psd_message, call. = FALSE)
      warn_msgs <- c(warn_msgs, .conley_psd_message)
    }
  }

  structure(
    list(
      parsed = parsed,
      y = y,
      X = X,
      Z = Z,
      W = W,
      data_cc = data_cc,
      cluster_id = cluster_id,
      residualized_instrument_sd = residualized_instrument_sd,
      violation_pattern_state = violation_pattern_state,
      violation_pattern_info = violation_pattern_info,
      warn_msgs = unique(warn_msgs),
      fe_engine = fe_engine,
      fe_present = !is.null(fe),
      df_fe = df_fe,
      vcov = vcov,
      scale_instrument = scale_instrument,
      iv_design = iv_design,
      ltz_fit = ltz_fit,
      ltz_A = ltz_A,
      bpe_joint = bpe_joint,
      bpe_diagnostics = bpe_diagnostics
    ),
    class = "spliv_prepared_design"
  )
}

# Fixed-effect residualization of an IV design ---------------------------------
.residualize_iv_design <- function(y, X, Z, fe = NULL, fe_engine = "fixest", data_cc = NULL) {
  W <- .build_W_from_XZ(X, Z)
  if (is.null(fe)) {
    return(list(y = y, X = X, Z = Z, W = W))
  }
  X <- .drop_intercept_and_constants(X)
  Z <- .drop_intercept_and_constants(Z)
  W <- .drop_intercept_and_constants(W)
  if (ncol(X) == 0 || ncol(Z) == 0) {
    stop("After FE intercept/constant removal, X and Z must each have at least one column.")
  }
  if (identical(fe_engine, "fixest")) {
    dm <- .demean_fixest(y = y, X = X, Z = Z, W = W, fe_fml = fe, data = data_cc)
  } else {
    fe_df <- .build_fe_frame(fe, data_cc)
    dm <- .demean_lfe(y = y, X = X, Z = Z, W = W, fe_list = fe_df)
  }
  X <- .drop_intercept_and_constants(dm$X)
  Z <- .drop_intercept_and_constants(dm$Z)
  if (ncol(X) == 0 || ncol(Z) == 0) {
    stop("Demeaning removed all variation from X or Z.")
  }
  list(y = dm$y, X = X, Z = Z, W = .drop_intercept_and_constants(dm$W))
}

#' Patterned Sensitivity Analysis for Plausibly Exogenous IV
#'
#' Main estimator for patterned sensitivity analysis of exclusion violations in
#' fixed-effect or residualized IV designs.
#'
#' @param formula IV formula `y ~ X | Z`. Ordinary exogenous controls must
#'   appear on both sides, for example `y ~ x + w | z + w`. The outcome may be
#'   a transformation such as `log(y)`; rows where it is not finite are dropped
#'   with a message.
#' @param data Data frame.
#' @param fe Optional one-sided formula of fixed effects.
#' @param fe_engine FE demeaning engine, one of `"fixest"` or `"lfe"`.
#' @param vcov One of `"iid"`, `"hc1"`, or `"cluster"`, or a [spliv_conley()]
#'   specification for Conley spatial and serial standard errors. See
#'   "Standard errors" in the Details of [spliv()] for the small-sample
#'   corrections.
#' @param cluster Cluster ids or one-sided formula, required when `vcov = "cluster"`.
#' @param method One of `"uci"`, `"ltz"`, or `"bpe"`. The default is the
#'   conventional UCI analysis.
#' @param prior Optional prior list with `mu` and `Omega` (or `omega`) for LTZ.
#'   When `violation_pattern` is supplied, patterned LTZ currently requires a
#'   scalar prior over the pattern coefficient.
#' @param delta Optional non-negative scalar sensitivity magnitude. With
#'   `scale_instrument = "residual_sd"`, delta is the direct outcome effect of
#'   a one-residual-SD instrument shift. With `scale_instrument = "none"`, it
#'   is the raw direct-effect coefficient. For UCI, delta supplies symmetric
#'   bounds `[-delta, +delta]`; for LTZ without an explicit prior, it is the
#'   standard deviation of a zero-mean normal direct-effect prior.
#' @param violation_pattern Optional `spliv_pattern()` object describing how the
#'   direct effect of the instrument may vary across observations. If omitted,
#'   LTZ/UCI use the uniform direct-effect behavior. With `bpe_design`, the
#'   pattern shapes the transport violation outside the subset.
#' @param bpe_design A pre-specified `bpe_design()` object. Supplying it turns
#'   the model into the joint BPE model: the subset interaction
#'   `instrument x 1[outside subset]` becomes the excluded instrument and the
#'   instrument itself stays in the outcome equation, so its direct effect is
#'   estimated jointly with the treatment effect. With `method = "bpe"` this
#'   gives the point estimate; with `method = "uci"` or `"ltz"`, `delta` (and an
#'   optional `violation_pattern`) bounds how much larger the direct effect may
#'   be outside the subset than inside it. See Details.
#' @param bpe_nuisance `"by_subset"` (default) estimates fixed effects,
#'   controls, and the intercept separately inside and outside the subset, as
#'   subset regressions do; `"shared"` uses one set for the whole sample.
#' @param bpe_min_n_S Minimum number of observations required both in the
#'   subset and outside it. Default `200`. This is a floor for estimating the
#'   subset-specific terms; weak identification is handled by the
#'   Anderson-Rubin interval rather than by a sample-size or F threshold.
#' @param bpe_min_clusters_S Minimum number of clusters required both in the
#'   subset and outside it when `vcov = "cluster"`. Default `30`.
#' @param bpe_min_varZ_S Minimum residual variance of the instrument required in
#'   each group. Default `1e-6`.
#' @param bpe_equiv_ratio Reporting threshold for the subset's first stage as a
#'   share of the full-sample first stage. Reported in the diagnostics; it does
#'   not determine eligibility, because the joint model does not require a zero
#'   first stage in the subset. Default `0.2`.
#' @param bpe_not_applicable Behavior when the BPE eligibility checks fail. One
#'   of `"na"` (default) to return NA estimates, or `"error"` to stop.
#' @param scale_instrument One of `"residual_sd"` (default) or `"none"`.
#' @param grid List controlling UCI bounds or other tuning parameters. For
#'   scalar UCI, if `grid$delta` is supplied and
#'   `grid$gmin`/`grid$gmax` are omitted, the package interprets `delta` as a
#'   direct-effect bound of `[-delta, +delta]` under the chosen
#'   `scale_instrument`. When `violation_pattern` is supplied, `grid$delta`
#'   instead refers to theta bounds over the pattern-scaled direct effect.
#'
#' @return Object of class `spliv_fit`.
#'
#' @details
#' UCI is the union of conventional IV confidence intervals over the specified
#' direct-effect bounds. LTZ propagates a local-to-zero prior mean and covariance
#' for the direct effect into the IV estimate and uncertainty.
#'
#' **Standard errors.** With \eqn{n} observations and \eqn{K} parameters,
#' `"iid"` uses RSS/(n - K), `"hc1"` multiplies the robust covariance by
#' n/(n - K), and `"cluster"` by G/(G - 1) (n - 1)/(n - K) with \eqn{G}
#' clusters. \eqn{K} counts the coefficients and the fixed effects absorbed by
#' demeaning, as fixest does by default: the levels of each fixed-effect
#' dimension, less one for each dimension beyond the first. Under clustered
#' errors a dimension nested in the clusters is not counted. spliv applies this
#' rule to every dimension; fixest skips the check for other dimensions when the
#' cluster variable is itself a fixed effect, so the two can differ in that
#' case. Fixed-effect singletons are kept (fixest drops them by default); they
#' leave the estimates unchanged and make HC1 and cluster standard errors
#' marginally larger. Conley standard errors (see [spliv_conley()]) have no
#' small-sample correction. Critical values are normal.
#'
#' `spliv` implements patterned sensitivity analysis for exclusion violations in
#' IV designs with fixed effects or other residualization steps. Researchers can
#' supply a theoretically motivated `spliv_pattern()` object to specify where
#' direct effects of an instrument are expected to be larger or smaller, and the
#' package then scales LTZ/UCI sensitivity along that pattern.
#'
#' The package does not estimate an unrestricted direct-effect field. Instead,
#' researchers supply a structured pattern and ask whether conclusions survive
#' direct effects scaled along that pattern.
#'
#' In applied work, users should usually vary `delta` over a range with
#' `spliv_sensitivity_path()` rather than report one arbitrary sensitivity
#' value.
#'
#' Patterned sensitivity currently supports one endogenous treatment, one
#' excluded instrument, and one researcher-specified pattern at a time.
#'
#' Confirmatory BPE is not a subgroup-search procedure. The researcher
#' supplies a pre-specified `bpe_design()` object with a substantive rationale
#' and a transportability rationale. The joint BPE model is
#' \deqn{y = \beta x + \gamma z + \textrm{nuisance} + u, \quad
#'       x = \pi_S z + \kappa\, z\, 1[\textrm{outside } S] + \textrm{nuisance} + v,}
#' with \eqn{z\, 1[\textrm{outside } S]} as the excluded instrument and
#' \eqn{z} as a control. It identifies \eqn{\beta} when the first stage
#' differs between the subset and the rest of the sample
#' (\eqn{\kappa \neq 0}). It does not require a zero first stage in the
#' subset; when \eqn{\pi_S = 0} it targets the same parameter as the earlier
#' plug-in BPE. Its identifying assumption is that the direct effect
#' \eqn{\gamma} is the same inside and outside the subset. When
#' \eqn{\pi_S \neq 0}, it also assumes that \eqn{\beta} is the same
#' inside and outside the subset; with different effects the estimator returns
#' \eqn{(\beta_{out}\pi_{out} - \beta_S\pi_S)/(\pi_{out} - \pi_S)}, which
#' puts negative weight on the subset. When \eqn{\pi_S = 0}, it estimates the
#' effect outside the subset. With
#' `method = "uci"` or `"ltz"`, the model adds
#' \eqn{\theta\, d\, \tilde z\, 1[\textrm{outside } S] / \sigma_{\tilde z}},
#' where \eqn{\tilde z} is the residualized instrument, \eqn{d} is the
#' optional `violation_pattern` (normalized among units outside the subset),
#' and `delta` bounds \eqn{|\theta|}.
#'
#' `fit$bpe_diagnostics` reports the subset and outside first stages, the
#' first-stage F statistic for their difference, an Anderson-Rubin interval for
#' the treatment effect (robust to a weak difference, and possibly unbounded),
#' the subset's first stage as a share of the full-sample first stage, and the
#' full-sample IV estimate. Eligibility depends on the pre-specification
#' checks, subset and outside sizes, cluster counts, and residual instrument
#' variation, not on the F statistic.
#'
#' @name spliv
#' @examples
#' set.seed(1)
#' d <- data.frame(y = rnorm(60), x = rnorm(60), z = rnorm(60), w = rnorm(60))
#' fit <- spliv(y ~ x + w | z + w, d)
#' fit$estimates
#' @export
spliv <- function(formula,
                  data,
                  fe = NULL,
                  fe_engine = c("fixest", "lfe"),
                  vcov = c("iid", "hc1", "cluster"),
                  cluster = NULL,
                  method = c("uci", "ltz", "bpe"),
                  prior = NULL,
                  delta = NULL,
                  violation_pattern = NULL,
                  bpe_design = NULL,
                  bpe_nuisance = c("by_subset", "shared"),
                  bpe_min_n_S = 200,
                  bpe_min_clusters_S = 30,
                  bpe_min_varZ_S = 1e-6,
                  bpe_equiv_ratio = 0.2,
                  bpe_not_applicable = c("na", "error"),
                  scale_instrument = c("residual_sd", "none"),
                  grid = list()) {
  method <- if (missing(method)) {
    "uci"
  } else {
    match.arg(tolower(method), c("uci", "ltz", "bpe"))
  }
  .spliv_impl(
    formula = formula,
    data = data,
    fe = fe,
    fe_engine = fe_engine,
    vcov = vcov,
    cluster = cluster,
    method = method,
    prior = prior,
    delta = delta,
    violation_pattern = violation_pattern,
    bpe_design = bpe_design,
    bpe_nuisance = bpe_nuisance,
    bpe_min_n_S = bpe_min_n_S,
    bpe_min_clusters_S = bpe_min_clusters_S,
    bpe_min_varZ_S = bpe_min_varZ_S,
    bpe_equiv_ratio = bpe_equiv_ratio,
    bpe_not_applicable = bpe_not_applicable,
    scale_instrument = scale_instrument,
    grid = grid
  )
}

.spliv_impl <- function(formula,
                        data,
                        fe = NULL,
                        fe_engine = c("fixest", "lfe"),
                        vcov = c("iid", "hc1", "cluster"),
                        cluster = NULL,
                        method = c("uci", "ltz", "bpe"),
                        prior = NULL,
                        delta = NULL,
                        violation_pattern = NULL,
                        bpe_design = NULL,
                        bpe_nuisance = c("by_subset", "shared"),
                        bpe_min_n_S = 200,
                        bpe_min_clusters_S = 30,
                        bpe_min_varZ_S = 1e-6,
                        bpe_equiv_ratio = 0.2,
                        bpe_not_applicable = c("na", "error"),
                        scale_instrument = c("residual_sd", "none"),
                        grid = list(),
                        .prepared = NULL,
                        .prepare_only = FALSE,
                        .prepare_path_cache = FALSE) {
  fe_engine <- match.arg(fe_engine)
  if (!inherits(vcov, "spliv_conley")) {
    vcov <- .normalize_vcov(vcov)$type
  }
  if (length(method) > 1L) {
    method <- method[[1L]]
  }
  method_out <- match.arg(tolower(method), c("ltz", "uci", "bpe"))
  bpe_not_applicable <- match.arg(tolower(bpe_not_applicable), c("na", "error"))
  bpe_nuisance <- match.arg(bpe_nuisance)
  scale_instrument <- match.arg(scale_instrument)

  # BPE is a design: with `bpe_design`, the model becomes the joint BPE model
  # (R/bpe_joint.R). `method = "bpe"` is its point estimate; `method = "uci"` or
  # `"ltz"` with `delta` or a pattern bounds the transport assumption.
  method_core <- if (identical(method_out, "bpe")) "ltz" else method_out
  bpe_requested <- identical(method_out, "bpe") || !is.null(bpe_design)
  if (bpe_requested && !inherits(bpe_design, "spliv_bpe_design")) {
    stop("`bpe_design` must be a `bpe_design()` object when `method = \"bpe\"`.")
  }
  if (identical(method_out, "bpe") && is.null(delta) && is.null(prior)) {
    delta <- 0
  }

  if (identical(method_out, "uci") && is.null(delta) &&
      is.null(grid$delta) && is.null(grid$gmin) && is.null(grid$gmax)) {
    delta <- 0
  }

  if (is.null(.prepared)) {
    .prepared <- .prepare_spliv_design(
      formula = formula,
      data = data,
      fe = fe,
      fe_engine = fe_engine,
      vcov = vcov,
      cluster = cluster,
      violation_pattern = violation_pattern,
      scale_instrument = scale_instrument,
      bpe_design = if (bpe_requested) bpe_design else NULL,
      bpe_nuisance = bpe_nuisance,
      bpe_level = grid$level %||% 0.95,
      bpe_equiv_ratio = bpe_equiv_ratio,
      bpe_min_n_S = bpe_min_n_S,
      bpe_min_clusters_S = bpe_min_clusters_S,
      bpe_min_varZ_S = bpe_min_varZ_S,
      path_method = method_core,
      prepare_path_cache = .prepare_path_cache
    )
  } else if (!inherits(.prepared, "spliv_prepared_design")) {
    stop("`.prepared` must be an internal prepared SPLIV design.")
  }

  parsed <- .prepared$parsed
  y <- .prepared$y
  X <- .prepared$X
  Z <- .prepared$Z
  W <- .prepared$W
  data_cc <- .prepared$data_cc
  cluster_id <- .prepared$cluster_id
  residualized_instrument_sd <- .prepared$residualized_instrument_sd
  violation_pattern_state <- .prepared$violation_pattern_state
  violation_pattern_info <- .prepared$violation_pattern_info
  fe_engine <- .prepared$fe_engine
  vcov <- .prepared$vcov
  scale_instrument <- .prepared$scale_instrument

  if (isTRUE(.prepare_only)) {
    return(.prepared)
  }

  bpe_diag <- .prepared$bpe_diagnostics
  err_msgs <- character(0)
  warn_msgs <- .prepared$warn_msgs %||% character(0)

  if (bpe_requested && isTRUE(bpe_diag$not_applicable)) {
    if (identical(bpe_not_applicable, "error")) {
      stop(bpe_diag$message)
    }
    err_msgs <- c(err_msgs, bpe_diag$message)
    return(.make_not_applicable_fit(
      call = match.call(),
      formula = formula,
      fe = fe,
      fe_engine = fe_engine,
      vcov = vcov,
      cluster = cluster,
      method_out = method_out,
      method_core = method_core,
      coef_names = colnames(X),
      prior = prior,
      grid = grid,
      bpe_diag = bpe_diag,
      msg = bpe_diag$message,
      y = y,
      X = X,
      Z = Z,
      W = W,
      cluster_id = cluster_id,
      scale_instrument = scale_instrument,
      residualized_instrument_sd = residualized_instrument_sd
    ))
  }

  if (method_core == "ltz") {
    if (!is.null(violation_pattern_state)) {
      theta_prior <- .coerce_pattern_ltz_prior(prior = prior, delta = delta)
      ltz <- .sp_ltz_mats(
        y = y,
        X = X,
        Z = Z,
        mu = theta_prior$mu,
        Omega = theta_prior$Omega,
        level = grid$level %||% 0.95,
        vcov = vcov,
        cluster_id = cluster_id,
        coef_names = colnames(X),
        inst_names = colnames(Z),
        direct_effect = violation_pattern_state$direct_effect,
        direct_effect_names = violation_pattern_state$direct_effect_names,
        prepared_design = .prepared$iv_design,
        df_fe = .prepared$df_fe,
        prepared_fit = .prepared$ltz_fit,
        prepared_A = .prepared$ltz_A
      )

      fit <- list(
        call = match.call(),
        formula = formula,
        fe = fe,
        fe_engine = if (is.null(fe)) NULL else fe_engine,
        vcov = vcov,
        cluster = cluster,
        method = method_out,
        method_core = method_core,
        estimates = ltz$table,
        beta_hat = ltz$beta,
        beta_iv = ltz$beta_iv,
        vcov_beta = ltz$vcov,
        prior = list(mu = theta_prior$mu, Omega = theta_prior$Omega),
        mu_used = ltz$mu_used,
        Omega_used = as.matrix(theta_prior$Omega),
        A = ltz$A,
        A_mu = ltz$A_mu,
        beta_shift = ltz$beta_shift,
        grid = c(grid, list(delta = delta)),
        bpe = bpe_requested,
        violation_pattern = violation_pattern_info,
        diag = list(
          bpe = bpe_diag,
          violation_pattern = violation_pattern_info,
          ltz = list(
            beta_iv = ltz$beta_iv,
            mu_used = ltz$mu_used,
            A = ltz$A,
            A_mu = ltz$A_mu,
            beta_shift = ltz$beta_shift,
            direct_effect_names = ltz$direct_effect_names
          )
        ),
        bpe_diagnostics = bpe_diag,
        scale_instrument = scale_instrument,
        residualized_instrument_sd = residualized_instrument_sd,
        errors = err_msgs,
        warnings = unique(warn_msgs),
        internals = list(y = y, X = X, Z = Z, W = W, cluster_id = cluster_id,
                         df_fe = .prepared$df_fe)
      )
      class(fit) <- "spliv_fit"
      return(fit)
    }

    if (!is.null(prior) && !is.null(delta)) {
      stop("Supply either `prior` or `delta` for LTZ, not both.")
    }
    if (is.null(prior) && !is.null(delta)) {
      prior <- .scalar_ltz_prior_from_delta(
        delta = delta,
        X = X,
        Z = Z,
        residualized_instrument_sd = residualized_instrument_sd,
        scale_instrument = scale_instrument
      )
    }
    if (is.null(prior)) {
      stop("LTZ requires `prior`, or request BPE via `method = \"bpe\"` with a confirmatory `bpe_design()`.")
    }

    mu <- prior$mu %||% prior$mu_hat
    Omega <- prior$Omega %||% prior$omega %||% prior$omega_hat
    if (is.null(mu) || is.null(Omega)) {
      stop("`prior` must include mu and Omega (or omega).")
    }

    ltz <- .sp_ltz_mats(
      y = y,
      X = X,
      Z = Z,
      mu = mu,
      Omega = Omega,
      level = grid$level %||% 0.95,
      vcov = vcov,
      cluster_id = cluster_id,
      coef_names = colnames(X),
      inst_names = colnames(Z),
      prepared_design = .prepared$iv_design,
      df_fe = .prepared$df_fe,
      prepared_fit = .prepared$ltz_fit,
      prepared_A = .prepared$ltz_A
    )

    fit <- list(
      call = match.call(),
      formula = formula,
      fe = fe,
      fe_engine = if (is.null(fe)) NULL else fe_engine,
      vcov = vcov,
      cluster = cluster,
      method = method_out,
      method_core = method_core,
      estimates = ltz$table,
      beta_hat = ltz$beta,
      beta_iv = ltz$beta_iv,
      vcov_beta = ltz$vcov,
      prior = list(mu = mu, Omega = Omega),
      mu_used = ltz$mu_used,
      Omega_used = as.matrix(Omega),
      A = ltz$A,
      A_mu = ltz$A_mu,
      beta_shift = ltz$beta_shift,
      grid = c(grid, list(delta = delta)),
      bpe = bpe_requested,
      violation_pattern = violation_pattern_info,
      diag = list(
        bpe = bpe_diag,
        violation_pattern = violation_pattern_info,
        ltz = list(
          beta_iv = ltz$beta_iv,
          mu_used = ltz$mu_used,
          A = ltz$A,
          A_mu = ltz$A_mu,
          beta_shift = ltz$beta_shift
        )
      ),
      bpe_diagnostics = bpe_diag,
      scale_instrument = scale_instrument,
      residualized_instrument_sd = residualized_instrument_sd,
      errors = err_msgs,
      warnings = unique(warn_msgs),
      internals = list(y = y, X = X, Z = Z, W = W, cluster_id = cluster_id,
                         df_fe = .prepared$df_fe)
    )
    class(fit) <- "spliv_fit"
    return(fit)
  }

  if (!is.null(delta) && (!is.null(grid$delta) || !is.null(grid$gmin) || !is.null(grid$gmax))) {
    stop("Supply either top-level `delta` or explicit `grid$delta`/`grid$gmin`/`grid$gmax`, not both.")
  }

  if (!is.null(violation_pattern_state)) {
    theta_delta <- delta %||% grid$delta %||% NULL
    steps <- grid$steps %||% grid$grid %||% 21
    if (length(steps) != 1) {
      stop("Patterned UCI currently supports a single grid length for one pattern coefficient.")
    }

    if (!is.null(theta_delta) && (is.null(grid$gmin) || is.null(grid$gmax))) {
      theta_delta <- as.numeric(theta_delta)
      if (length(theta_delta) != 1 || !is.finite(theta_delta) || theta_delta < 0) {
        stop(
          "`delta` must be a non-negative finite scalar for patterned UCI (including BPE transport); ",
          "use `grid = list(gmin = ..., gmax = ...)` for an asymmetric range."
        )
      }
      gmin <- grid$gmin %||% -theta_delta
      gmax <- grid$gmax %||% theta_delta
    } else {
      gmin <- grid$gmin %||% -1
      gmax <- grid$gmax %||% 1
    }
    if (length(gmin) != 1 || length(gmax) != 1 || !is.finite(gmin) || !is.finite(gmax)) {
      stop("Patterned UCI currently requires scalar theta bounds.")
    }

    gamma_grid <- .make_gamma_grid(gmin = as.numeric(gmin), gmax = as.numeric(gmax), steps = as.integer(steps))
    uci <- .sp_uci_mats(
      y = y,
      X = X,
      Z = Z,
      inst_idx = 1L,
      gamma_grid = gamma_grid,
      level = grid$level %||% 0.95,
      vcov = vcov,
      cluster_id = cluster_id,
      coef_names = colnames(X),
      direct_effect = violation_pattern_state$direct_effect,
      direct_effect_names = violation_pattern_state$direct_effect_names,
      prepared_design = .prepared$iv_design,
      df_fe = .prepared$df_fe
    )
    warn_msgs <- c(warn_msgs, attr(uci, "notes"))

    fit <- list(
      call = match.call(),
      formula = formula,
      fe = fe,
      fe_engine = if (is.null(fe)) NULL else fe_engine,
      vcov = vcov,
      cluster = cluster,
      method = method_out,
      method_core = method_core,
      estimates = uci,
      beta_hat = NA_real_,
      vcov_beta = NULL,
      prior = prior,
      mu_used = NULL,
      Omega_used = NULL,
      grid = c(
        grid,
        list(
          inst = violation_pattern_state$instrument,
          delta = theta_delta,
          gmin = as.numeric(gmin),
          gmax = as.numeric(gmax),
          steps = as.integer(steps),
          parameter = "theta"
        )
      ),
      bpe = bpe_requested,
      violation_pattern = violation_pattern_info,
      diag = list(
        bpe = bpe_diag,
        violation_pattern = violation_pattern_info
      ),
      bpe_diagnostics = bpe_diag,
      scale_instrument = scale_instrument,
      residualized_instrument_sd = residualized_instrument_sd,
      errors = err_msgs,
      warnings = unique(warn_msgs),
      internals = list(y = y, X = X, Z = Z, W = W, cluster_id = cluster_id,
                         df_fe = .prepared$df_fe)
    )
    class(fit) <- "spliv_fit"
    return(fit)
  }

  if (!is.null(delta)) {
    grid$delta <- delta
  }

  inst <- grid$inst %||% .default_uci_inst(X, Z)
  if (is.character(inst)) {
    if (!all(inst %in% colnames(Z))) {
      stop("`grid$inst` contains names not in Z.")
    }
    inst_idx <- match(inst, colnames(Z))
  } else {
    inst_idx <- as.integer(inst)
    inst <- colnames(Z)[inst_idx]
  }

  p <- length(inst_idx)
  steps <- grid$steps %||% grid$grid %||% rep(21, p)
  if (length(steps) == 1) {
    steps <- rep(steps, p)
  }

  if (!is.null(grid$delta) && (is.null(grid$gmin) || is.null(grid$gmax))) {
    bounds <- .delta_bounds_from_scale(
      delta = grid$delta,
      inst = inst,
      residualized_instrument_sd = residualized_instrument_sd,
      scale_instrument = scale_instrument
    )
    gmin <- grid$gmin %||% bounds$gmin
    gmax <- grid$gmax %||% bounds$gmax
  } else {
    gmin <- grid$gmin %||% rep(-1, p)
    gmax <- grid$gmax %||% rep(1, p)
  }
  if (length(gmin) == 1) gmin <- rep(gmin, p)
  if (length(gmax) == 1) gmax <- rep(gmax, p)

  gamma_grid <- .make_gamma_grid(gmin = gmin, gmax = gmax, steps = steps)
  uci <- .sp_uci_mats(
    y = y,
    X = X,
    Z = Z,
    inst_idx = inst_idx,
    gamma_grid = gamma_grid,
    level = grid$level %||% 0.95,
    vcov = vcov,
    cluster_id = cluster_id,
    coef_names = colnames(X),
    prepared_design = .prepared$iv_design,
    df_fe = .prepared$df_fe
  )
  warn_msgs <- c(warn_msgs, attr(uci, "notes"))

  fit <- list(
    call = match.call(),
    formula = formula,
    fe = fe,
    fe_engine = if (is.null(fe)) NULL else fe_engine,
    vcov = vcov,
    cluster = cluster,
    method = method_out,
    method_core = method_core,
    estimates = uci,
    beta_hat = NA_real_,
    vcov_beta = NULL,
    prior = prior,
    mu_used = NULL,
    Omega_used = NULL,
    grid = c(grid, list(inst = inst, gmin = gmin, gmax = gmax, steps = steps, parameter = "gamma")),
    bpe = bpe_requested,
    violation_pattern = violation_pattern_info,
    diag = list(
      bpe = bpe_diag,
      violation_pattern = violation_pattern_info
    ),
    bpe_diagnostics = bpe_diag,
    scale_instrument = scale_instrument,
    residualized_instrument_sd = residualized_instrument_sd,
    errors = err_msgs,
    warnings = unique(warn_msgs),
    internals = list(y = y, X = X, Z = Z, W = W, cluster_id = cluster_id,
                         df_fe = .prepared$df_fe)
  )
  class(fit) <- "spliv_fit"
  fit
}

#' @export
print.spliv_fit <- function(x, ...) {
  cat("spliv fit\n")
  cat("  method:", x$method, "\n")
  if (!is.null(x$fe)) {
    cat("  FE:", deparse(x$fe), "(engine:", x$fe_engine, ")\n")
  }
  if (isTRUE(x$bpe) && identical(x$method, "bpe")) {
    cat("  transport assumption: the instrument's direct effect is the same inside and outside the subset\n")
  } else if (isTRUE(x$bpe) && !is.null(x$violation_pattern)) {
    cat("  transport violation:", x$violation_pattern$name,
        "(direct effect outside the subset minus inside it, per SD of the instrument)\n")
  } else if (!is.null(x$violation_pattern)) {
    cat("  violation pattern:", x$violation_pattern$name,
        paste0("(normalize = \"", x$violation_pattern$normalize, "\")"), "\n")
    w <- x$violation_pattern$effective_weight
    if (!is.null(w) && is.finite(w)) {
      cat("  effective weight relative to a uniform direct effect:", format(signif(w, 3)), "\n")
    }
  }
  if (length(x$errors) > 0) {
    cat("  errors:", paste(x$errors, collapse = " | "), "\n")
  }
  if (isTRUE(x$bpe) && !is.null(x$bpe_diagnostics)) {
    b <- x$bpe_diagnostics
    ar <- b$anderson_rubin
    fmt <- function(v) format(signif(v, 4))
    cat("  BPE design:", b$design_name, paste0("(nuisance: ", b$nuisance, ")"), "\n")
    cat("    first stage in subset / outside:", fmt(b$first_stage_S[["estimate"]]), "/",
        fmt(b$first_stage_outside[["estimate"]]), "; F for the difference:", fmt(b$first_stage_F), "\n")
    cat("    Anderson-Rubin interval:", if (identical(ar$type, "two rays")) {
      paste0("(-Inf, ", fmt(ar$gap[1]), "] and [", fmt(ar$gap[2]), ", Inf)")
    } else {
      paste0("[", fmt(ar$lower), ", ", fmt(ar$upper), "]")
    }, "\n")
  }
  if (length(x$warnings) > 0) {
    cat("  notes:", paste(x$warnings, collapse = "\n         "), "\n")
  }
  print(x$estimates)
  invisible(x)
}
