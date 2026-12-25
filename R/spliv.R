.get_cluster_id <- function(cluster, data_cc) {
  if (is.null(cluster)) {
    return(NULL)
  }
  if (inherits(cluster, "formula")) {
    mf <- stats::model.frame(cluster, data = data_cc, na.action = stats::na.pass)
    if (ncol(mf) != 1) {
      stop("`cluster` must name one variable, e.g. ~ gid; multiway clustering is not supported.")
    }
    return(mf[[1]])
  }
  if (length(cluster) != nrow(data_cc)) {
    stop("A cluster vector must have one value per row of `data`; or give a one-sided formula such as ~ state.")
  }
  if (anyNA(cluster)) {
    stop("The cluster ids contain missing values.")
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

# Instruments whose direct effect UCI relaxes: every excluded instrument unless
# `grid$inst` names some. A model without an excluded instrument has no
# exclusion restriction to relax.
.uci_instruments <- function(X, Z, inst = NULL) {
  if (!is.null(inst)) {
    if (is.character(inst)) {
      if (!all(inst %in% colnames(Z))) {
        stop("`grid$inst` contains names not in Z: ", paste(setdiff(inst, colnames(Z)), collapse = ", "))
      }
      return(inst)
    }
    return(colnames(Z)[as.integer(inst)])
  }
  setdiff(colnames(Z), c(colnames(X), "(Intercept)"))
}

# Scale of each instrument's direct effect: residual SD, or 1 for raw units ----
.instrument_scale <- function(inst, residualized_instrument_sd, scale_instrument) {
  if (identical(scale_instrument, "none")) {
    return(stats::setNames(rep(1, length(inst)), inst))
  }
  sd_inst <- residualized_instrument_sd[inst]
  if (any(!is.finite(sd_inst)) || any(sd_inst <= 0)) {
    stop(
      "Each relaxed instrument needs a positive residual SD when `scale_instrument = 'residual_sd'`; ",
      "`grid$inst` must name excluded instruments."
    )
  }
  stats::setNames(as.numeric(sd_inst), inst)
}

# The direct-effect regressor of a UCI analysis and its scale -----------------
.uci_direct_effect <- function(prepared, grid = list()) {
  state <- prepared$violation_pattern_state
  if (!is.null(state)) {
    return(list(G = as.matrix(state$direct_effect), inst = state$instrument, scale = 1, pattern = TRUE))
  }
  inst <- .uci_instruments(prepared$X, prepared$Z, grid$inst)
  if (!length(inst)) {
    inst <- setdiff(colnames(prepared$Z), "(Intercept)")[1]
    if (is.na(inst)) inst <- colnames(prepared$Z)[1]
    return(list(G = prepared$Z[, inst, drop = FALSE], inst = inst, scale = 1, pattern = FALSE,
                no_excluded = TRUE))
  }
  list(G = prepared$Z[, inst, drop = FALSE], inst = inst,
       scale = .instrument_scale(inst, prepared$residualized_instrument_sd, prepared$scale_instrument),
       pattern = FALSE)
}

.validate_steps <- function(steps, p) {
  steps <- as.numeric(steps)
  if (length(steps) == 1L) steps <- rep(steps, p)
  if (length(steps) != p || any(!is.finite(steps)) || any(steps < 1) || any(steps != round(steps))) {
    stop("`grid$steps` must be a positive whole number, or one per relaxed instrument.")
  }
  as.integer(steps)
}

.validate_level <- function(level) {
  level <- as.numeric(level %||% 0.95)
  if (length(level) != 1L || !is.finite(level) || level <= 0 || level >= 1) {
    stop("`grid$level` must be a number between 0 and 1, such as 0.95.")
  }
  level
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
#'   roughly a factor of `1 / w`. The weight describes the shift in the
#'   estimate; UCI intervals also depend on how the pattern changes the
#'   standard error, so it guides the comparison of intervals without making
#'   them equal.
#'
#'   With several excluded instruments, a direct effect \eqn{\theta_k d_i
#'   \tilde z_{ik}} of instrument \eqn{k} moves the estimate by \eqn{\theta_k
#'   A_k(d)}, with \eqn{A_k(d) = \sum_i \hat x_i d_i \tilde z_{ik} / \sum_i
#'   \hat x_i^2} and \eqn{\hat x} the residualized first-stage fitted value.
#'   For UCI, where `delta` bounds every coefficient, the weight compares the
#'   largest shifts, \eqn{w = \sum_k |A_k(d)| / \sum_k |A_k(1)|}; for LTZ,
#'   where `delta` is the prior SD of every coefficient, it compares the SDs of
#'   the shift, \eqn{w = \sqrt{\sum_k A_k(d)^2 / \sum_k A_k(1)^2}}. Both use
#'   the same `delta` for every instrument and equal the weight above when there
#'   is one. `effective_weight_by_instrument` gives \eqn{A_k(d) / A_k(1)}, the
#'   weight when only instrument \eqn{k} has a direct effect.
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
      "Patterned sensitivity currently supports one endogenous treatment. ",
      "Please fit a model with exactly one endogenous regressor."
    )
  }

  list(x_name = target_x[[1]], z_names = z_names)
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

# LTZ prior on the patterned direct effects, one per excluded instrument ------
# `mu` is a scalar (the same mean for every instrument) or one value per
# instrument; `Omega` is a scalar, one variance per instrument, or a q x q
# matrix. `delta` gives mean zero and variance delta^2 for each instrument,
# independently. All are per residual SD of each instrument (raw units with
# scale_instrument = "none"), scaled by the normalized pattern.
.coerce_pattern_ltz_prior <- function(prior, delta = NULL, instruments = "z") {
  q <- length(instruments)
  if (!is.null(prior) && !is.null(delta)) {
    stop("Supply either `prior` or `delta` for LTZ patterned sensitivity, not both.")
  }

  if (!is.null(prior)) {
    mu <- prior$mu %||% prior$mu_hat %||% NULL
    Omega <- prior$Omega %||% prior$omega %||% prior$omega_hat %||% NULL
    if (is.null(mu) || is.null(Omega)) {
      stop("Patterned LTZ requires `prior$mu` and `prior$Omega` (or `omega`).")
    }
    mu <- as.numeric(mu)
    if (length(mu) == 1L) mu <- rep(mu, q)
    if (length(mu) != q || any(!is.finite(mu))) {
      stop("Patterned LTZ needs a finite prior mean: a scalar or one value per excluded instrument (",
           paste(sprintf("`%s`", instruments), collapse = ", "), ").")
    }
    if (!is.matrix(Omega)) {
      Omega <- as.numeric(Omega)
      if (length(Omega) == 1L) Omega <- rep(Omega, q)
      if (length(Omega) != q) {
        stop("Patterned LTZ needs `prior$Omega` as a scalar, one variance per excluded instrument, ",
             "or a ", q, " x ", q, " matrix.")
      }
      Omega <- diag(Omega, nrow = q)
    }
    if (any(dim(Omega) != c(q, q)) || any(!is.finite(Omega)) ||
        min(eigen((Omega + t(Omega)) / 2, symmetric = TRUE, only.values = TRUE)$values) < -1e-12) {
      stop("Patterned LTZ needs `prior$Omega` to be a positive semidefinite ", q, " x ", q, " matrix.")
    }
    dimnames(Omega) <- list(instruments, instruments)
    return(list(mu = stats::setNames(mu, instruments), Omega = Omega))
  }

  if (is.null(delta)) {
    stop("Patterned LTZ requires either `delta` or a `prior`.")
  }
  delta <- as.numeric(delta)
  if (length(delta) == 1L) delta <- rep(delta, q)
  if (length(delta) != q || any(!is.finite(delta)) || any(delta < 0)) {
    stop("`delta` must be a non-negative finite scalar, or one value per excluded instrument, ",
         "for patterned LTZ.")
  }
  list(mu = stats::setNames(rep(0, q), instruments),
       Omega = matrix(diag(delta^2, nrow = q), q, q, dimnames = list(instruments, instruments)))
}

# LTZ prior on the direct effects of the excluded instruments ------------------
# `mu` and `Omega` are given per residual SD of each instrument (raw units with
# scale_instrument = "none"), over the excluded instruments only. A scalar mean
# applies to every instrument; a scalar or vector `Omega` is a diagonal. The
# prior is returned over all columns of Z in raw units, as the LTZ algebra uses.
.ltz_prior_from_user <- function(prior, X, Z, residualized_instrument_sd, scale_instrument) {
  excl <- setdiff(colnames(Z), c(colnames(X), "(Intercept)"))
  q <- length(excl)
  mu <- prior$mu %||% prior$mu_hat
  Omega <- prior$Omega %||% prior$omega %||% prior$omega_hat
  if (is.null(mu) || is.null(Omega)) {
    stop("`prior` must include `mu` and `Omega` (or `omega`).")
  }
  if (isTRUE(prior$raw)) {
    # From the deprecated sp_prior_ltz(): raw units over every column of Z
    if (length(mu) != ncol(Z) || any(dim(as.matrix(Omega)) != ncol(Z))) {
      stop("This `prior` from sp_prior_ltz() does not match the instruments of the model.")
    }
    Omega <- as.matrix(Omega)
    dimnames(Omega) <- list(colnames(Z), colnames(Z))
    return(list(mu = stats::setNames(as.numeric(mu), colnames(Z)), Omega = Omega, user = prior))
  }
  if (!q) {
    if (all(as.numeric(mu) == 0) && all(as.numeric(Omega) == 0)) {
      zero <- matrix(0, ncol(Z), ncol(Z), dimnames = list(colnames(Z), colnames(Z)))
      return(list(mu = stats::setNames(rep(0, ncol(Z)), colnames(Z)), Omega = zero,
                  user = list(mu = numeric(0), Omega = matrix(0, 0, 0), instruments = character(0))))
    }
    stop("No excluded instrument: there is no exclusion restriction for an LTZ prior to relax.")
  }
  if ((length(mu) == ncol(Z) && ncol(Z) != q) || (is.matrix(Omega) && nrow(Omega) == ncol(Z) && ncol(Z) != q)) {
    stop(
      "Since spliv 0.3.2 an LTZ `prior` covers only the excluded instrument(s) (",
      paste(sprintf("`%s`", excl), collapse = ", "), "), per residual SD of each instrument ",
      "(raw units with scale_instrument = \"none\"). Give `mu` of length ", q,
      " and `Omega` as a ", q, " x ", q, " matrix, a vector of variances, or a scalar."
    )
  }
  mu <- as.numeric(mu)
  if (length(mu) == 1L) mu <- rep(mu, q)
  if (length(mu) != q || any(!is.finite(mu))) {
    stop("`prior$mu` must be a finite scalar or have one value per excluded instrument.")
  }
  if (!is.matrix(Omega)) {
    Omega <- as.numeric(Omega)
    if (length(Omega) == 1L) Omega <- rep(Omega, q)
    if (length(Omega) != q) {
      stop("`prior$Omega` must be a scalar, one variance per excluded instrument, or a ", q, " x ", q, " matrix.")
    }
    Omega <- diag(Omega, nrow = q)
  }
  if (any(dim(Omega) != c(q, q)) || any(!is.finite(Omega)) ||
      min(eigen((Omega + t(Omega)) / 2, symmetric = TRUE, only.values = TRUE)$values) < -1e-12) {
    stop("`prior$Omega` must be a positive semidefinite ", q, " x ", q, " matrix.")
  }
  dimnames(Omega) <- list(excl, excl)
  names(mu) <- excl
  scale <- .instrument_scale(excl, residualized_instrument_sd, scale_instrument)
  mu_raw <- stats::setNames(rep(0, ncol(Z)), colnames(Z))
  mu_raw[excl] <- mu / scale
  Omega_raw <- matrix(0, ncol(Z), ncol(Z), dimnames = list(colnames(Z), colnames(Z)))
  Omega_raw[excl, excl] <- Omega / outer(scale, scale)
  list(mu = mu_raw, Omega = Omega_raw, user = list(mu = mu, Omega = Omega, instruments = excl))
}

.prepare_violation_pattern <- function(violation_pattern,
                                       data,
                                       sample_idx,
                                       X,
                                       Z,
                                       residualized_instrument_sd,
                                       scale_instrument,
                                       W = NULL,
                                       fe_present = FALSE,
                                       method = c("uci", "ltz")) {
  method <- match.arg(method)
  if (!inherits(violation_pattern, "spliv_pattern")) {
    stop("`violation_pattern` must inherit from class `spliv_pattern`.")
  }

  targets <- .spliv_pattern_targets(X, Z)
  pattern_eval <- .spliv_eval_pattern_sample(
    pattern = violation_pattern,
    data = data,
    sample_idx = sample_idx
  )

  # The pattern scales each instrument's identifying variation: the instrument
  # residualized on fixed effects and controls. This makes the direct effect
  # invariant to the instrument's location and to how controls enter, and
  # matches the residualization behind `residualized_instrument_sd`. With
  # several excluded instruments, each gets its own patterned direct effect,
  # and so its own column of the direct-effect regressor.
  z_names <- targets$z_names
  q <- length(z_names)
  z_resid <- vapply(z_names, function(z) {
    .bpe_residualize_vector(Z[, z, drop = TRUE], W_sub = W, fe_present = fe_present)
  }, numeric(nrow(Z)))
  z_resid <- matrix(z_resid, nrow = nrow(Z), dimnames = list(NULL, z_names))
  z_scaled <- vapply(z_names, function(z) {
    .spliv_pattern_scale_vector(
      z_vec = z_resid[, z],
      z_name = z,
      residualized_instrument_sd = residualized_instrument_sd,
      scale_instrument = scale_instrument
    )$values
  }, numeric(nrow(Z)))
  z_scaled <- matrix(z_scaled, nrow = nrow(Z), dimnames = list(NULL, z_names))

  # Effective weight: how much the pattern moves the treatment estimate relative
  # to a uniform direct effect of the same delta. A direct effect theta_k on
  # instrument k moves the estimate by theta_k * A_k(d), with
  # A_k(d) = sum(xhat * d * z_k) / sum(xhat^2). UCI bounds every theta_k by delta,
  # so the largest shift is delta * sum |A_k(d)|; LTZ gives every theta_k the
  # prior SD delta, so the shift has SD delta * sqrt(sum A_k(d)^2). With one
  # instrument both reduce to sum(z^2 * d) / sum(z^2).
  d <- as.numeric(pattern_eval$values)
  if (q == 1L) {
    z2 <- z_resid[, 1]^2
    effective_weight <- sum(z2 * d) / sum(z2)
    weight_by_instrument <- stats::setNames(effective_weight, z_names)
  } else {
    x_resid <- .bpe_residualize_vector(X[, targets$x_name, drop = TRUE], W_sub = W, fe_present = fe_present)
    pi_hat <- tryCatch(qr.coef(qr(z_scaled), x_resid), error = function(e) rep(NA_real_, q))
    x_hat <- as.numeric(z_scaled %*% ifelse(is.na(pi_hat), 0, pi_hat))
    shift_d <- colSums(x_hat * d * z_scaled)
    shift_1 <- colSums(x_hat * z_scaled)
    size <- if (identical(method, "ltz")) function(a) sqrt(sum(a^2)) else function(a) sum(abs(a))
    effective_weight <- if (size(shift_1) > 0) size(shift_d) / size(shift_1) else NA_real_
    weight_by_instrument <- stats::setNames(ifelse(shift_1 == 0, NA_real_, shift_d / shift_1), z_names)
  }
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
    weight_by_instrument <- weight_by_instrument / effective_scale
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

  direct_effect_mat <- d * z_scaled
  colnames(direct_effect_mat) <- paste0("theta_", z_names, "_pattern")
  direct_effect <- as.numeric(direct_effect_mat)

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
    effective_weight_by_instrument = weight_by_instrument,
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
    instrument = z_names,
    endogenous_treatment = targets$x_name,
    warnings = pattern_eval$warnings
  )

  list(
    direct_effect = direct_effect_mat,
    direct_effect_names = colnames(direct_effect_mat),
    info = info,
    instrument = z_names,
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
                                  prepare_path_cache = FALSE,
                                  check_first_stage = TRUE) {
  fe_engine <- match.arg(fe_engine)
  vcov_spec <- .normalize_vcov(vcov)
  vcov <- vcov_spec$type
  scale_instrument <- match.arg(scale_instrument)
  bpe_nuisance <- match.arg(bpe_nuisance)

  if (!is.null(cluster) && !identical(vcov, "cluster")) {
    warning("`cluster` is ignored unless `vcov = \"cluster\"`.", call. = FALSE)
    cluster <- NULL
  }
  # A cluster vector with one value per row of `data` is handled like a cluster
  # formula: rows with a missing cluster are dropped with the other missing
  # values, and the ids follow the rows kept.
  if (!is.null(cluster) && !inherits(cluster, "formula") && length(cluster) == nrow(data)) {
    data[[".spliv_cluster_id"]] <- cluster
    cluster <- ~ .spliv_cluster_id
  }

  # BPE: evaluate the subset on the full data, so a logical vector lines up
  # with its rows; rows with a missing subset value are dropped with the other
  # missing values rather than joining the comparison group.
  subset_note <- character(0)
  if (!is.null(bpe_design)) {
    s_full <- .bpe_subset_values(bpe_design, data)
    if (anyNA(s_full)) {
      subset_note <- paste0(
        sum(is.na(s_full)), " row(s) with a missing value of the BPE subset `", bpe_design$name, "` were dropped."
      )
    }
    data[[".spliv_bpe_subset"]] <- s_full
  }

  extra_vars <- unique(c(all.vars(fe), all.vars(cluster), if (!is.null(bpe_design)) ".spliv_bpe_subset",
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
  rank <- .resolve_collinearity(res$X, res$Z, singular_ok = !is.null(bpe_joint))
  X <- rank$X
  Z <- rank$Z
  W <- .build_W_from_XZ(X, Z)
  # Notes name only the user's variables: the joint BPE model's subset terms
  # are absorbed by subset-specific fixed effects by design.
  user_cols <- setdiff(union(colnames(parsed$X), colnames(parsed$Z)), "(Intercept)")
  absorbed <- intersect(res$dropped %||% character(0), user_cols)
  design_notes <- c(
    subset_note,
    if (length(absorbed)) paste0("Dropped control(s) that do not vary within the fixed effects: ",
                                 paste(sprintf("`%s`", absorbed), collapse = ", "), "."),
    rank$notes[vapply(rank$cols, function(v) any(v %in% user_cols), logical(1))]
  )
  for (note in design_notes) {
    warning(note, call. = FALSE)
  }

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
  warn_msgs <- design_notes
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
      fe_present = !is.null(fe),
      method = path_method %||% "uci"
    )
    violation_pattern_info <- violation_pattern_state$info
    warn_msgs <- c(warn_msgs, violation_pattern_state$warnings %||% character(0))
  }

  # The prepared IV design carries the fixed-effect count to every variance
  # computed from this design.
  .sensitivity_path_preparation_event("iv_design_preparation", prepare_path_cache)
  iv_design <- tryCatch(
    .prepare_iv_2sls_design(X = X, Z = Z, vcov = vcov, cluster_id = cluster_id, df_fe = df_fe),
    spliv_singular_first_stage = function(e) {
      if (is.null(bpe_joint)) stop(e)
      NULL
    }
  )
  if (is.null(iv_design)) {
    # BPE with (nearly) equal first stages: no Wald estimate; the
    # Anderson-Rubin set in the diagnostics still applies.
    bpe_diagnostics$not_applicable <- TRUE
    bpe_diagnostics$message <- paste(
      "The first stages inside and outside the BPE subset are too close to estimate the treatment effect;",
      "see the Anderson-Rubin set in `fit$bpe_diagnostics$anderson_rubin`."
    )
  }
  ltz_fit <- NULL
  ltz_A <- NULL
  if (isTRUE(prepare_path_cache) && !is.null(iv_design)) {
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

  # First-stage strength, reported once per prepared design. BPE reports the F
  # statistic for the first-stage difference in its own diagnostics.
  first_stage <- NULL
  if (is.null(bpe_joint) && isTRUE(check_first_stage)) {
    first_stage <- tryCatch(
      .first_stage_F(X, Z, vcov = vcov, cluster_id = cluster_id, df_fe = df_fe),
      error = function(e) NULL
    )
    weak <- first_stage[is.finite(first_stage$F) & first_stage$F < 10, , drop = FALSE]
    if (!is.null(weak) && nrow(weak)) {
      msg <- paste0(
        "Weak first stage: F = ", paste(format(signif(weak$F, 3)), collapse = ", "), " for ",
        paste(sprintf("`%s`", weak$treatment), collapse = ", "), " (below 10). UCI and LTZ intervals ",
        "assume a strong first stage; the Anderson-Rubin test in spliv_ri() does not."
      )
      warning(msg, call. = FALSE)
      warn_msgs <- c(warn_msgs, msg)
    }
  }

  # A Conley covariance that needs repair is reported once per prepared design.
  if (identical(vcov, "conley") && !is.null(iv_design)) {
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
      first_stage = first_stage,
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
  endo <- setdiff(colnames(X), colnames(Z))
  excl <- setdiff(colnames(Z), colnames(X))
  named <- setdiff(union(colnames(X), colnames(Z)), "(Intercept)")
  X <- .drop_intercept_and_constants(X)
  Z <- .drop_intercept_and_constants(Z)
  W <- .drop_intercept_and_constants(W)
  if (identical(fe_engine, "fixest")) {
    dm <- .demean_fixest(y = y, X = X, Z = Z, W = W, fe_fml = fe, data = data_cc)
  } else {
    fe_df <- .build_fe_frame(fe, data_cc)
    dm <- .demean_lfe(y = y, X = X, Z = Z, W = W, fe_list = fe_df)
  }
  # Columns the fixed effects absorb: an error for a treatment or an excluded
  # instrument, a note for a control.
  gone <- unique(c(setdiff(named, c(colnames(X), colnames(Z))),
                   .absorbed_columns(X, dm$X), .absorbed_columns(Z, dm$Z)))
  if (any(gone %in% endo)) {
    stop("The treatment ", paste(sprintf("`%s`", intersect(gone, endo)), collapse = ", "),
         " does not vary within the fixed effects.")
  }
  if (any(gone %in% excl)) {
    stop("The instrument ", paste(sprintf("`%s`", intersect(gone, excl)), collapse = ", "),
         " does not vary within the fixed effects.")
  }
  X <- dm$X[, setdiff(colnames(dm$X), gone), drop = FALSE]
  Z <- dm$Z[, setdiff(colnames(dm$Z), gone), drop = FALSE]
  list(y = dm$y, X = X, Z = Z, W = .build_W_from_XZ(X, Z), dropped = gone)
}

#' Patterned Sensitivity Analysis for Plausibly Exogenous IV
#'
#' Main estimator for patterned sensitivity analysis of exclusion violations in
#' fixed-effect or residualized IV designs.
#'
#' @param formula IV formula `y ~ X | Z`. Ordinary exogenous controls must
#'   appear on both sides, for example `y ~ x + w | z + w`. The outcome may be
#'   a transformation such as `log(y)`; rows where it is not finite are dropped
#'   with a message. The instruments follow the outcome equation's intercept:
#'   `y ~ x - 1 | z` fits no intercept in either equation. A control collinear
#'   with other controls or the fixed effects is dropped with a warning; a
#'   treatment or excluded instrument that is collinear, or that the fixed
#'   effects absorb, is an error.
#' @param data Data frame.
#' @param fe Optional one-sided formula of fixed effects, such as
#'   `~ unit + year`. `a^b` adds the interaction of `a` and `b` as one fixed
#'   effect, as in fixest. Other fixest syntax (varying slopes) is not
#'   supported.
#' @param fe_engine FE demeaning engine, one of `"fixest"` or `"lfe"`.
#' @param vcov One of `"iid"`, `"hc1"`, or `"cluster"`, or a [spliv_conley()]
#'   specification for Conley spatial and serial standard errors. See
#'   "Standard errors" in the Details of [spliv()] for the small-sample
#'   corrections.
#' @param cluster One-sided formula naming the cluster variable (`~ state`),
#'   or a vector with one cluster id per row of `data`. Rows with a missing
#'   cluster id are dropped. Required when `vcov = "cluster"` and ignored, with
#'   a warning, otherwise. Multiway clustering is not supported.
#' @param method One of `"uci"`, `"ltz"`, or `"bpe"`. The default is the
#'   conventional UCI analysis.
#' @param prior Optional LTZ prior, a list with `mu` and `Omega` (or `omega`)
#'   for the direct effects of the excluded instruments, in the units of
#'   `delta`: per residual SD of each instrument, or raw with
#'   `scale_instrument = "none"`. A scalar `mu` applies to every excluded
#'   instrument; `Omega` may be a scalar, a vector of variances or a square
#'   matrix with one row per excluded instrument. With `violation_pattern`, the
#'   prior is over the pattern coefficients, one per excluded instrument, in the
#'   same layout. Before spliv 0.3.2 an
#'   explicit prior covered every column of Z in raw units; that layout now
#'   gives an error that explains the change.
#' @param delta Optional non-negative sensitivity magnitude. With
#'   `scale_instrument = "residual_sd"`, delta is the direct outcome effect of
#'   a one-residual-SD shift in an instrument. With `scale_instrument = "none"`,
#'   it is the raw direct-effect coefficient. Every excluded instrument is
#'   relaxed, so the results do not depend on the order of the instruments;
#'   give one value per instrument to relax them by different amounts, or name
#'   some in `grid$inst`. For UCI, delta gives the bounds `[-delta, +delta]`
#'   on each instrument's direct effect; for LTZ without an explicit prior, it
#'   is the standard deviation of a zero-mean normal prior on each.
#' @param violation_pattern Optional `spliv_pattern()` object describing how the
#'   direct effect of the instrument may vary across observations. If omitted,
#'   LTZ/UCI use the uniform direct-effect behavior. With several excluded
#'   instruments, each gets a direct effect with the same pattern and its own
#'   coefficient: `delta` bounds each coefficient (UCI) or is the prior SD of
#'   each (LTZ), as in uniform sensitivity, and `grid$inst` cannot be used.
#'   With `bpe_design`, the pattern shapes the transport violation outside the
#'   subset.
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
#' @param grid List of UCI settings and the confidence level:
#'   * `level`: confidence level, between 0 and 1 (default 0.95).
#'   * `inst`: the excluded instruments to relax (default: all).
#'   * `delta`, or `gmin` and `gmax`: the bounds on each relaxed instrument's
#'     direct effect, in the units of `delta` (per residual SD, or raw with
#'     `scale_instrument = "none"`). Before spliv 0.3.2, `gmin` and `gmax` were
#'     in raw units without a pattern. The bounds actually applied to the raw
#'     coefficients are returned in `fit$grid$gamma_min` and `gamma_max`.
#'   * `steps`: grid points per instrument. The UCI bounds are exact whatever
#'     the value, because the closed form evaluates the corners of the box.
#'
#'   With `violation_pattern`, `delta`, `gmin` and `gmax` bound the pattern
#'   coefficient instead.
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
#' **First stage.** UCI and LTZ fits report `fit$first_stage`, the F
#' statistic for the excluded instruments in each treatment's first stage,
#' computed with the fit's variance. Below 10, spliv warns: UCI and LTZ
#' intervals assume a strong first stage, while the Anderson-Rubin test in
#' [spliv_ri()] does not.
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
                        .prepare_path_cache = FALSE,
                        .check_first_stage = TRUE) {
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
  for (arg in c("bpe_min_n_S", "bpe_min_clusters_S", "bpe_min_varZ_S", "bpe_equiv_ratio")) {
    v <- get(arg)
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v < 0) {
      stop("`", arg, "` must be a non-negative number.")
    }
  }
  if (!is.list(grid)) {
    stop("`grid` must be a list.")
  }
  .validate_level(grid$level)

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
      bpe_level = .validate_level(grid$level),
      bpe_equiv_ratio = bpe_equiv_ratio,
      bpe_min_n_S = bpe_min_n_S,
      bpe_min_clusters_S = bpe_min_clusters_S,
      bpe_min_varZ_S = bpe_min_varZ_S,
      path_method = method_core,
      prepare_path_cache = .prepare_path_cache,
      check_first_stage = .check_first_stage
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
      theta_prior <- .coerce_pattern_ltz_prior(
        prior = prior, delta = delta,
        instruments = violation_pattern_state$instrument %||% colnames(violation_pattern_state$direct_effect)
      )
      ltz <- .sp_ltz_mats(
        y = y,
        X = X,
        Z = Z,
        mu = theta_prior$mu,
        Omega = theta_prior$Omega,
        level = .validate_level(grid$level),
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
        first_stage = .prepared$first_stage,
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
      # `delta`: a zero-mean prior with SD delta on each excluded instrument
      delta <- as.numeric(delta)
      if (!length(delta) || any(!is.finite(delta)) || any(delta < 0)) {
        stop("`delta` must contain non-negative finite values.")
      }
      prior <- list(mu = 0, Omega = delta^2)
    }
    if (is.null(prior)) {
      stop("LTZ requires `prior` or `delta`, or request BPE via `method = \"bpe\"` with a confirmatory `bpe_design()`.")
    }
    prior_raw <- .ltz_prior_from_user(prior, X, Z, residualized_instrument_sd, scale_instrument)
    mu <- prior_raw$mu
    Omega <- prior_raw$Omega

    ltz <- .sp_ltz_mats(
      y = y,
      X = X,
      Z = Z,
      mu = mu,
      Omega = Omega,
      level = .validate_level(grid$level),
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
      prior = prior_raw$user,
      prior_raw = list(mu = mu, Omega = Omega),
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
      first_stage = .prepared$first_stage,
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
    # One patterned direct effect per excluded instrument (one for BPE
    # transport); bounds are scalars or one value per instrument, and the box
    # spans every combination, as for uniform UCI.
    p_theta <- ncol(as.matrix(violation_pattern_state$direct_effect))
    theta_inst <- violation_pattern_state$instrument
    if (!is.null(grid$inst)) {
      named <- if (is.character(grid$inst)) grid$inst else colnames(Z)[as.integer(grid$inst)]
      if (!setequal(named, theta_inst)) {
        stop(
          "A `violation_pattern` relaxes every excluded instrument (",
          paste(sprintf("`%s`", theta_inst), collapse = ", "), "); `grid$inst` cannot select ",
          "some of them. Drop `grid$inst`, or set the bound of an instrument to zero with ",
          "`grid = list(gmin = ..., gmax = ...)`."
        )
      }
    }
    theta_delta <- delta %||% grid$delta %||% NULL
    steps <- .validate_steps(grid$steps %||% grid$grid %||% 21, p_theta)

    if (!is.null(theta_delta) && (is.null(grid$gmin) || is.null(grid$gmax))) {
      theta_delta <- as.numeric(theta_delta)
      if (!length(theta_delta) %in% c(1L, p_theta) || any(!is.finite(theta_delta)) || any(theta_delta < 0)) {
        stop(
          "`delta` must be a non-negative finite scalar, or one value per excluded instrument, for ",
          "patterned UCI (including BPE transport); use `grid = list(gmin = ..., gmax = ...)` for an ",
          "asymmetric range."
        )
      }
      gmin <- grid$gmin %||% -theta_delta
      gmax <- grid$gmax %||% theta_delta
    } else {
      gmin <- grid$gmin %||% -1
      gmax <- grid$gmax %||% 1
    }
    gmin <- as.numeric(gmin)
    gmax <- as.numeric(gmax)
    if (!length(gmin) %in% c(1L, p_theta) || !length(gmax) %in% c(1L, p_theta) ||
        any(!is.finite(c(gmin, gmax)))) {
      stop("Patterned UCI needs finite theta bounds: scalars or one value per excluded instrument (",
           paste(sprintf("`%s`", theta_inst), collapse = ", "), ").")
    }
    gmin <- rep_len(gmin, p_theta)
    gmax <- rep_len(gmax, p_theta)
    if (any(gmin > gmax)) {
      stop("UCI bounds must satisfy `grid$gmin <= grid$gmax`.")
    }

    gamma_grid <- .make_gamma_grid(gmin = gmin, gmax = gmax, steps = steps)
    uci <- .sp_uci_mats(
      y = y,
      X = X,
      Z = Z,
      inst_idx = seq_len(p_theta),
      gamma_grid = gamma_grid,
      level = .validate_level(grid$level),
      vcov = vcov,
      cluster_id = cluster_id,
      coef_names = colnames(X),
      direct_effect = violation_pattern_state$direct_effect,
      direct_effect_names = violation_pattern_state$direct_effect_names,
      prepared_design = .prepared$iv_design,
      df_fe = .prepared$df_fe,
      prepared_terms = .prepared$uci_terms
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
          inst = theta_inst,
          delta = theta_delta,
          gmin = gmin,
          gmax = gmax,
          steps = steps,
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
      first_stage = .prepared$first_stage,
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

  # Every excluded instrument is relaxed unless `grid$inst` names some. Bounds
  # (`delta`, `grid$gmin`, `grid$gmax`) are per residual SD of each instrument,
  # or raw with scale_instrument = "none"; the closed form puts the bounds at
  # the corners of the box, which the grid always contains.
  de <- .uci_direct_effect(.prepared, grid)
  inst <- de$inst
  inst_idx <- match(inst, colnames(Z))
  p <- length(inst)
  steps <- .validate_steps(grid$steps %||% grid$grid %||% 21, p)
  if (!is.null(grid$delta) && (is.null(grid$gmin) || is.null(grid$gmax))) {
    d <- as.numeric(grid$delta)
    if (!length(d) || any(!is.finite(d)) || any(d < 0)) {
      stop("`delta` must contain non-negative finite values.")
    }
    gmin <- grid$gmin %||% -d
    gmax <- grid$gmax %||% d
  } else {
    gmin <- grid$gmin %||% -1
    gmax <- grid$gmax %||% 1
  }
  gmin <- as.numeric(gmin)
  gmax <- as.numeric(gmax)
  if (!length(gmin) %in% c(1L, p) || !length(gmax) %in% c(1L, p)) {
    stop("`delta`, `grid$gmin` and `grid$gmax` must be scalars or have one value per relaxed instrument (",
         paste(sprintf("`%s`", inst), collapse = ", "), ").")
  }
  gmin <- rep_len(gmin, p)
  gmax <- rep_len(gmax, p)
  if (any(!is.finite(c(gmin, gmax))) || any(gmin > gmax)) {
    stop("UCI bounds must be finite with `grid$gmin <= grid$gmax`.")
  }
  if (isTRUE(de$no_excluded) && any(c(gmin, gmax) != 0)) {
    stop("No excluded instrument: there is no exclusion restriction for UCI to relax.")
  }
  gamma_min <- gmin / de$scale
  gamma_max <- gmax / de$scale

  gamma_grid <- .make_gamma_grid(gmin = gamma_min, gmax = gamma_max, steps = steps)
  uci <- .sp_uci_mats(
    y = y,
    X = X,
    Z = Z,
    inst_idx = inst_idx,
    gamma_grid = gamma_grid,
    level = .validate_level(grid$level),
    vcov = vcov,
    cluster_id = cluster_id,
    coef_names = colnames(X),
    prepared_design = .prepared$iv_design,
    df_fe = .prepared$df_fe,
    prepared_terms = .prepared$uci_terms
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
    grid = c(grid, list(inst = unname(inst), gmin = unname(gmin), gmax = unname(gmax),
                        gamma_min = unname(gamma_min), gamma_max = unname(gamma_max),
                        steps = steps, parameter = "gamma",
                        units = if (identical(scale_instrument, "none")) "raw" else "per residual SD")),
    bpe = bpe_requested,
    violation_pattern = violation_pattern_info,
    diag = list(
      bpe = bpe_diag,
      violation_pattern = violation_pattern_info
    ),
    bpe_diagnostics = bpe_diag,
    first_stage = .prepared$first_stage,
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
  n <- NROW(x$internals$X)
  vc <- if (is.character(x$vcov)) x$vcov else "conley"
  cat("  observations:", n, "; standard errors:", vc, "\n")
  if (!is.null(x$fe)) {
    cat("  FE:", deparse(x$fe), "(engine:", x$fe_engine, ")\n")
  }
  delta <- x$grid$delta
  if (!is.null(delta) && !isTRUE(x$bpe)) {
    cat("  delta:", paste(format(signif(delta, 4)), collapse = ", "),
        if (identical(x$scale_instrument, "none")) "(raw units)" else "(per residual SD of the instrument)", "\n")
  }
  if (!is.null(x$first_stage)) {
    cat("  first-stage F:", paste(paste0(x$first_stage$treatment, " ", format(signif(x$first_stage$F, 4))),
                                  collapse = "; "), "\n")
  }
  if (isTRUE(x$bpe) && identical(x$method, "bpe") && !is.null(delta) && any(delta > 0)) {
    cat("  transport assumption relaxed: normal prior with SD", format(signif(delta, 4)),
        "on how much larger the direct effect is outside the subset (per SD of the instrument)\n")
  } else if (isTRUE(x$bpe) && identical(x$method, "bpe")) {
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
    wk <- x$violation_pattern$effective_weight_by_instrument
    if (length(wk) > 1L) {
      cat("  effective weight by instrument:",
          paste(sprintf("%s %s", names(wk), format(signif(wk, 3))), collapse = ", "), "\n")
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
