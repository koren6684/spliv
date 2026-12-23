## ============================================================================
## Joint BPE design
##
## spliv 0.2.x estimated the instrument's direct effect from the reduced form in
## a subset S whose first stage was assumed to be zero, and carried it into the
## full sample as an LTZ prior. That reduced form estimates gamma + beta * pi_S,
## so any first stage left in S contaminates the prior.
##
## The joint design estimates beta and the direct effect gamma in one model:
##   y = beta x + gamma z + nuisance + u
##   x = pi_S z + kappa (z * 1[not S]) + nuisance + v
## with z * 1[not S] as the excluded instrument and z kept in the outcome
## equation, so gamma is common to S and its complement. Identification needs
## the first stage to differ between S and the rest (kappa != 0), not to be zero
## in S. When pi_S = 0, both this and the plug-in estimator target beta.
##
## The transport assumption (the direct effect is the same inside and outside
## S) is the exclusion restriction of the interaction. spliv's UCI and LTZ bound
## its violation through the direct-effect regressor
##   theta * d_i * 1[not S]_i * z~_i / sd(z~),
## where z~ is the instrument residualized on the nuisance terms and d is an
## optional pattern normalized among units outside S.
##
## Nuisance terms (fixed effects, controls, intercept) are estimated separately
## for S and its complement by default ("by_subset"), as in subset regressions;
## "shared" uses one set for the whole sample.
## ============================================================================


## ---- Design matrices ----------------------------------------------------------

# Interact every fixed-effect variable with the subset indicator --------------
.bpe_interact_fe <- function(fe, data_cc, s) {
  vars <- all.vars(fe)
  new_names <- paste0(".bpe_fe_", vars)
  for (k in seq_along(vars)) {
    data_cc[[new_names[k]]] <- interaction(data_cc[[vars[k]]], s, drop = TRUE)
  }
  swap <- stats::setNames(lapply(new_names, as.name), vars)
  rhs <- do.call(substitute, list(fe[[2L]], swap))
  list(fe = stats::as.formula(call("~", rhs), env = environment(fe)), data_cc = data_cc)
}

.bpe_check_transport_rationale <- function(design) {
  r <- design$transportability_rationale
  is.character(r) && length(r) == 1L && !is.na(r) && nzchar(trimws(r))
}

# Build the joint problem from a parsed IV formula ----------------------------
.bpe_joint_problem <- function(parsed, data, fe, design, nuisance = c("by_subset", "shared")) {
  nuisance <- match.arg(nuisance)
  .bpe_require_confirmatory_design(design)

  data_cc <- data[parsed$keep, , drop = FALSE]
  if (".spliv_bpe_subset" %in% names(data_cc)) {
    s <- as.logical(data_cc[[".spliv_bpe_subset"]])
    eval_warnings <- character(0)
    if (all(s)) stop("BPE subset `", design$name, "` selected all observations.")
    if (!any(s)) stop("BPE subset `", design$name, "` selected no observations.")
  } else {
    s_eval <- bpe_eval_subset(design, data_cc)
    eval_warnings <- attr(s_eval, "bpe_warnings", exact = TRUE) %||% character(0)
    s <- as.logical(s_eval)
  }
  outside <- as.numeric(!s)

  X <- parsed$X
  Z <- parsed$Z
  x_names <- setdiff(colnames(X), colnames(Z))
  if (length(x_names) != 1) {
    stop(
      "BPE currently supports one endogenous treatment and one excluded instrument. ",
      "Please fit a model with exactly one endogenous regressor."
    )
  }
  z_names <- .spliv_excluded_instruments(X, Z)
  if (length(z_names) != 1) {
    stop(
      "BPE currently supports one endogenous treatment and one excluded instrument. ",
      "Please fit a model with exactly one excluded instrument."
    )
  }
  x_name <- x_names[[1]]
  z_name <- z_names[[1]]
  excl_name <- paste0(z_name, ":outside_subset")

  has_intercept <- "(Intercept)" %in% colnames(X)
  w_names <- setdiff(intersect(colnames(X), colnames(Z)), "(Intercept)")
  W <- X[, w_names, drop = FALSE]
  z <- Z[, z_name]

  if (identical(nuisance, "by_subset")) {
    nuis <- matrix(0, nrow(X), 0)
    if (has_intercept) {
      nuis <- cbind("(Intercept)" = 1, subset = as.numeric(s))
    }
    if (length(w_names)) {
      W_in <- W * as.numeric(s)
      W_out <- W * outside
      colnames(W_in) <- paste0(w_names, ":subset")
      colnames(W_out) <- paste0(w_names, ":outside_subset")
      nuis <- cbind(nuis, W_in, W_out)
    }
  } else {
    nuis <- if (has_intercept) cbind("(Intercept)" = rep(1, nrow(X)), W) else W
  }

  # Z columns that are neither in X nor the instrument (e.g., an intercept that
  # the formula dropped from X) stay as they were.
  z_extra <- setdiff(colnames(Z), c(colnames(X), z_name))
  X_joint <- cbind(X[, x_name, drop = FALSE], z, nuis)
  colnames(X_joint)[1:2] <- c(x_name, z_name)
  Z_joint <- cbind(z * outside, z, nuis, Z[, z_extra, drop = FALSE])
  colnames(Z_joint)[1:2] <- c(excl_name, z_name)

  fe_joint <- fe
  if (!is.null(fe) && identical(nuisance, "by_subset")) {
    inter <- .bpe_interact_fe(fe, data_cc, s)
    fe_joint <- inter$fe
    data_cc <- inter$data_cc
  }

  list(
    X = X_joint,
    Z = as.matrix(Z_joint),
    fe = fe_joint,
    data_cc = data_cc,
    s = s,
    x_name = x_name,
    z_name = z_name,
    excl_name = excl_name,
    nuisance = nuisance,
    original = list(y = parsed$y, X = X, Z = Z, fe = fe, data_cc = data[parsed$keep, , drop = FALSE]),
    design = design,
    audit = .bpe_design_audit(design, parsed, z_name),
    eval_warnings = eval_warnings
  )
}


## ---- Transport-violation regressor --------------------------------------------

.bpe_transport_state <- function(violation_pattern, data, sample_idx, Z, W, fe_present,
                                 joint, scale_instrument) {
  z_name <- joint$z_name
  s <- joint$s
  outside <- !s

  W_other <- W[, setdiff(colnames(W), z_name), drop = FALSE]
  z_resid <- .bpe_residualize_vector(Z[, z_name, drop = TRUE], W_sub = W_other, fe_present = fe_present)
  sd_z <- if (identical(scale_instrument, "none")) 1 else stats::sd(z_resid)
  if (!is.finite(sd_z) || sd_z <= 0) {
    stop("The instrument has no residual variation after the BPE nuisance terms.")
  }

  warnings <- character(0)
  if (is.null(violation_pattern)) {
    d <- rep(1, length(z_resid))
    name <- "Uniform transport violation"
    rationale <- "The direct effect may differ by the same amount everywhere outside the BPE subset."
    normalize <- "none"
    pattern_type <- "uniform"
    raw_summary <- NULL
  } else {
    if (!inherits(violation_pattern, "spliv_pattern")) {
      stop("`violation_pattern` must inherit from class `spliv_pattern`.")
    }
    pattern_eval <- .spliv_eval_pattern_sample(violation_pattern, data = data, sample_idx = sample_idx)
    # The transport violation applies only outside the subset, so center and
    # normalize the pattern among those units.
    d <- as.numeric(pattern_eval$raw_values)
    if (isTRUE(violation_pattern$center)) {
      d <- d - mean(d[outside])
    }
    d_out <- d[outside]
    pattern_scale <- switch(violation_pattern$normalize,
      max_abs = ,
      effective = max(abs(d_out)),
      mean_abs = mean(abs(d_out)),
      sd = stats::sd(d_out),
      none = 1
    )
    if (!is.finite(pattern_scale) || pattern_scale <= 0) {
      stop("Violation pattern `", violation_pattern$name, "` has no variation outside the BPE subset.")
    }
    d <- d / pattern_scale
    name <- violation_pattern$name
    rationale <- violation_pattern$rationale
    normalize <- violation_pattern$normalize
    pattern_type <- violation_pattern$pattern_type
    raw_summary <- pattern_eval$raw_summary
    warnings <- pattern_eval$warnings
  }

  # Effective weight among units outside S, relative to a uniform violation
  z2 <- z_resid^2 * outside
  effective_weight <- sum(z2 * d) / sum(z2)
  effective_scale <- 1
  if (identical(normalize, "effective")) {
    if (!is.finite(effective_weight) || abs(effective_weight) < sqrt(.Machine$double.eps)) {
      stop("Violation pattern `", name, "` has an effective weight of zero outside the BPE subset.")
    }
    effective_scale <- effective_weight
    d <- d / effective_scale
    effective_weight <- 1
  }

  direct_effect <- d * outside * z_resid / sd_z
  direct_effect_mat <- matrix(direct_effect, ncol = 1, dimnames = list(NULL, "theta_transport"))

  info <- list(
    name = name,
    rationale = rationale,
    pattern_type = pattern_type,
    normalize = normalize,
    transport = TRUE,
    raw_pattern_summary = raw_summary,
    normalized_pattern_summary = .spliv_pattern_summary(d[outside]),
    effective_weight = effective_weight,
    effective_scale = effective_scale,
    direct_effect_regressor_summary = .spliv_pattern_summary(direct_effect),
    delta_theta_interpretation = paste(
      "Theta/Delta is how much larger the direct effect of a one residual-SD instrument shift",
      "is outside the BPE subset than inside it, in outcome units."
    ),
    residual_sd_scaling_used = identical(scale_instrument, "residual_sd"),
    instrument = z_name,
    endogenous_treatment = joint$x_name,
    warnings = warnings
  )

  list(
    direct_effect = direct_effect_mat,
    direct_effect_names = colnames(direct_effect_mat),
    info = info,
    instrument = z_name,
    endogenous_treatment = joint$x_name,
    warnings = warnings
  )
}


## ---- Diagnostics -------------------------------------------------------------

# OLS coefficient j of y and x on the same regressors, with their joint
# covariance under spliv's covariance conventions -----------------------------
.ols_pair_coef <- function(y, x, M, j, vcov, cluster_id = NULL, df_fe = 0) {
  n <- nrow(M)
  m <- ncol(M)
  # Parameters for the small-sample corrections, absorbed fixed effects included
  m_df <- m + df_fe
  MMinv <- .safe_solve(crossprod(M))
  h <- as.numeric(M %*% MMinv[, j])
  b <- c(y = sum(h * y), x = sum(h * x))
  e_y <- as.numeric(y - M %*% (MMinv %*% crossprod(M, y)))
  e_x <- as.numeric(x - M %*% (MMinv %*% crossprod(M, x)))

  if (identical(vcov, "iid")) {
    S <- crossprod(cbind(e_y, e_x)) / max(1, n - m_df)
    V <- S * sum(h^2)
  } else {
    sc <- cbind(h * e_y, h * e_x)
    V <- .dep_factor(vcov, n, m_df, cluster_id) * .dep_cross(sc, sc, vcov, cluster_id)
    if (identical(vcov, "conley")) {
      V <- .psd_fix(V)
    }
  }
  dimnames(V) <- list(c("y", "x"), c("y", "x"))
  list(coef = b, vcov = V)
}

# Anderson-Rubin interval for beta in the just-identified joint model ---------
# Inverts the test that the reduced-form coefficient on the excluded
# instrument equals beta times its first-stage coefficient.
.anderson_rubin_interval <- function(rf, fs, V, level = 0.95) {
  q2 <- stats::qnorm(1 - (1 - level) / 2)^2
  a <- fs^2 - q2 * V["x", "x"]
  b <- rf * fs - q2 * V["y", "x"]
  c0 <- rf^2 - q2 * V["y", "y"]
  disc <- b^2 - a * c0
  tol <- sqrt(.Machine$double.eps) * max(1, abs(b), abs(a * c0))

  if (abs(a) <= tol) {
    if (abs(b) <= tol) {
      return(list(type = if (c0 <= 0) "whole line" else "empty", lower = -Inf, upper = Inf))
    }
    root <- c0 / (2 * b)
    return(if (b > 0) list(type = "ray", lower = root, upper = Inf) else
      list(type = "ray", lower = -Inf, upper = root))
  }
  if (a > 0) {
    if (disc < 0) {
      return(list(type = "empty", lower = NA_real_, upper = NA_real_))
    }
    r <- sort(c((b - sqrt(disc)) / a, (b + sqrt(disc)) / a))
    return(list(type = "bounded", lower = r[1], upper = r[2]))
  }
  if (disc < 0) {
    return(list(type = "whole line", lower = -Inf, upper = Inf))
  }
  r <- sort(c((b - sqrt(disc)) / a, (b + sqrt(disc)) / a))
  list(type = "two rays", lower = -Inf, upper = Inf, gap = r)
}

.bpe_joint_diagnostics <- function(y, X, Z, W, cluster_id, vcov, fe_present, joint,
                                   df_fe = 0, df_fe_original = 0,
                                   original_demeaned, level = 0.95, equiv_ratio = 0.2,
                                   min_n_S = 200, min_clusters_S = 30, min_varZ_S = 1e-6) {
  q <- stats::qnorm(1 - (1 - level) / 2)
  s <- joint$s
  x_name <- joint$x_name
  z_name <- joint$z_name
  excl_name <- joint$excl_name
  x <- as.numeric(X[, x_name])

  # Sizes, clusters, and residual instrument variation by group
  n_S <- sum(s)
  n_out <- sum(!s)
  clusters_S <- if (identical(vcov, "cluster")) length(unique(cluster_id[s])) else NA_integer_
  clusters_out <- if (identical(vcov, "cluster")) length(unique(cluster_id[!s])) else NA_integer_
  W_other <- W[, setdiff(colnames(W), z_name), drop = FALSE]
  z_resid <- .bpe_residualize_vector(Z[, z_name, drop = TRUE], W_sub = W_other, fe_present = fe_present)
  varZ_S <- stats::var(z_resid[s])
  varZ_out <- stats::var(z_resid[!s])

  # First stage and reduced form in the joint model
  j_z <- match(z_name, colnames(Z))
  j_ex <- match(excl_name, colnames(Z))
  pz <- .ols_pair_coef(y, x, Z, j_z, vcov, cluster_id, df_fe = df_fe)
  pe <- .ols_pair_coef(y, x, Z, j_ex, vcov, cluster_id, df_fe = df_fe)
  pi_S <- unname(pz$coef["x"])
  se_pi_S <- sqrt(pz$vcov["x", "x"])
  # kappa: first stage outside the subset minus first stage inside it
  kappa <- unname(pe$coef["x"])
  se_kappa <- sqrt(pe$vcov["x", "x"])
  first_stage_F <- (kappa / se_kappa)^2
  ar <- .anderson_rubin_interval(rf = unname(pe$coef["y"]), fs = kappa, V = pe$vcov, level = level)

  # Full-sample (original) first stage and IV estimate for comparison
  o <- original_demeaned
  oz <- match(z_name, colnames(o$Z))
  fs_full <- .ols_pair_coef(o$y, as.numeric(o$X[, x_name]), o$Z, oz, vcov, cluster_id,
                            df_fe = df_fe_original)
  pi_full <- unname(fs_full$coef["x"])
  iv_full <- .iv_2sls_mats(o$y, o$X, o$Z, vcov = vcov, cluster_id = cluster_id,
                           df_fe = df_fe_original)
  jx <- match(x_name, colnames(o$X))
  beta_full <- iv_full$beta[jx]
  se_full <- sqrt(iv_full$vcov[jx, jx])

  # Delta-method interval for pi_S / pi_full, with the covariance of the two
  # first stages from their influence functions on the same rows
  ratio <- pi_S / pi_full
  se_fs_full <- sqrt(fs_full$vcov["x", "x"])
  infl <- function(M, x, j) {
    Minv <- solve(crossprod(M))
    e <- as.numeric(x - M %*% (Minv %*% crossprod(M, x)))
    as.numeric(M %*% Minv[, j]) * e
  }
  psi <- cbind(infl(Z, x, j_z), infl(o$Z, as.numeric(o$X[, x_name]), oz))
  C <- .dep_cross(psi, psi, if (identical(vcov, "iid")) "hc1" else vcov, cluster_id)
  rho <- if (all(diag(C) > 0)) C[1, 2] / sqrt(C[1, 1] * C[2, 2]) else 0
  se_ratio <- sqrt(max(0, se_pi_S^2 + ratio^2 * se_fs_full^2 - 2 * ratio * rho * se_pi_S * se_fs_full)) / abs(pi_full)
  ratio_ci <- ratio + c(-1, 1) * q * se_ratio

  # Eligibility: pre-specification, sizes, clusters, and instrument variation.
  # The first-stage F is reported, not used as a cutoff; weak designs get a
  # wide or unbounded Anderson-Rubin interval instead.
  checks <- c(
    transportability_rationale = .bpe_check_transport_rationale(joint$design),
    n_S = n_S >= min_n_S,
    n_outside = n_out >= min_n_S,
    clusters_S = if (is.na(clusters_S)) TRUE else clusters_S >= min_clusters_S,
    clusters_outside = if (is.na(clusters_out)) TRUE else clusters_out >= min_clusters_S,
    varZ_S = is.finite(varZ_S) && varZ_S >= min_varZ_S,
    varZ_outside = is.finite(varZ_out) && varZ_out >= min_varZ_S
  )
  failed <- names(checks)[!checks]
  messages <- c(
    transportability_rationale = "the design has no transportability rationale",
    n_S = paste0("the subset has ", n_S, " observations (minimum ", min_n_S, ")"),
    n_outside = paste0("the rest of the sample has ", n_out, " observations (minimum ", min_n_S, ")"),
    clusters_S = paste0("the subset has ", clusters_S, " clusters (minimum ", min_clusters_S, ")"),
    clusters_outside = paste0("the rest of the sample has ", clusters_out, " clusters (minimum ", min_clusters_S, ")"),
    varZ_S = "the instrument has too little residual variation in the subset",
    varZ_outside = "the instrument has too little residual variation outside the subset"
  )
  message <- if (length(failed)) {
    paste0("BPE is not applicable: ", paste(messages[failed], collapse = "; "), ".")
  } else {
    "BPE eligibility checks passed."
  }

  weak_note <- if (!identical(ar$type, "bounded")) {
    paste0(
      "The first stage differs little between the subset and the rest of the sample (F = ",
      format(signif(first_stage_F, 3)), "); the Anderson-Rubin interval is ", ar$type, "."
    )
  } else {
    character(0)
  }

  structure(
    list(
      design_name = joint$design$name,
      rationale = joint$design$rationale,
      transportability_rationale = joint$design$transportability_rationale,
      nuisance = joint$nuisance,
      n_S = n_S,
      n_outside = n_out,
      clusters_S = clusters_S,
      clusters_outside = clusters_out,
      varZ_S = varZ_S,
      varZ_outside = varZ_out,
      first_stage_S = c(estimate = pi_S, std.error = se_pi_S,
                        conf.low = pi_S - q * se_pi_S, conf.high = pi_S + q * se_pi_S),
      first_stage_outside = c(estimate = pi_S + kappa),
      first_stage_difference = c(estimate = kappa, std.error = se_kappa),
      first_stage_F = first_stage_F,
      first_stage_full = c(estimate = pi_full, std.error = sqrt(fs_full$vcov["x", "x"])),
      first_stage_ratio = c(estimate = pi_S / pi_full, conf.low = ratio_ci[1], conf.high = ratio_ci[2]),
      equiv_ratio = equiv_ratio,
      first_stage_ratio_within = all(abs(ratio_ci) <= equiv_ratio),
      anderson_rubin = c(ar, level = level),
      baseline_iv = c(estimate = beta_full, std.error = se_full,
                      conf.low = beta_full - q * se_full, conf.high = beta_full + q * se_full),
      eligibility_checks = checks,
      eligibility_passed = !length(failed),
      not_applicable = length(failed) > 0,
      message = message,
      audit = joint$audit,
      warnings = unique(c(joint$eval_warnings, joint$audit$warnings, weak_note)),
      instrument = z_name,
      excluded_instrument = excl_name,
      treatment = x_name
    ),
    class = "spliv_bpe_validation"
  )
}

#' @export
print.spliv_bpe_validation <- function(x, ...) {
  cat("BPE design:", x$design_name, paste0("(nuisance: ", x$nuisance, ")"), "\n")
  cat("  observations in subset / outside:", x$n_S, "/", x$n_outside, "\n")
  fmt <- function(v) format(signif(v, 4))
  cat("  first stage in subset:", fmt(x$first_stage_S[["estimate"]]),
      paste0("[", fmt(x$first_stage_S[["conf.low"]]), ", ", fmt(x$first_stage_S[["conf.high"]]), "]"),
      "; outside:", fmt(x$first_stage_outside[["estimate"]]),
      "; full sample:", fmt(x$first_stage_full[["estimate"]]), "\n")
  cat("  subset first stage as a share of the full-sample first stage:",
      paste0("[", fmt(x$first_stage_ratio[["conf.low"]]), ", ", fmt(x$first_stage_ratio[["conf.high"]]), "]"),
      "\n")
  cat("  first-stage F for the subset difference:", fmt(x$first_stage_F), "\n")
  ar <- x$anderson_rubin
  cat("  Anderson-Rubin interval:", if (identical(ar$type, "two rays")) {
    paste0("(-Inf, ", fmt(ar$gap[1]), "] and [", fmt(ar$gap[2]), ", Inf)")
  } else {
    paste0("[", fmt(ar$lower), ", ", fmt(ar$upper), "]")
  }, "\n")
  cat(" ", x$message, "\n")
  invisible(x)
}
