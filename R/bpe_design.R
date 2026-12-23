#' Create a Confirmatory BPE Design Object
#'
#' Creates a researcher-specified design object for confirmatory BPE. The subset
#' must be justified outside the outcome analysis and should represent a
#' theoretically motivated instrument-inactive subset.
#'
#' @param name Short design name.
#' @param subset Subset specification. Accepts a one-sided formula, a
#'   `function(data)`, a logical vector of length `nrow(data)`, or a character
#'   string naming a logical column in `data`.
#' @param rationale Non-empty substantive justification for the subset.
#' @param variables_used Optional character vector describing the design
#'   variables used to define the subset. This is required for function-based
#'   subsets unless the package can safely infer the variables.
#' @param subset_type Optional short label such as `"theory_defined"` or
#'   `"design_based"`.
#' @param pre_specified Logical indicator for confirmatory use. Confirmatory BPE
#'   requires `TRUE`.
#' @param transportability_rationale Optional at construction time. A non-empty
#'   description of why the direct effect learned in the subset may be
#'   informative for the target sample is required for confirmatory validation
#'   and estimation.
#' @param notes Optional free-form notes.
#'
#' @return An object of class `"spliv_bpe_design"`.
#' @examples
#' design <- bpe_design(
#'   "Inactive subset", ~ inactive,
#'   rationale = "The treatment channel is absent in this subset.",
#'   variables_used = "inactive", pre_specified = TRUE,
#'   transportability_rationale = "The same direct-effect mechanism applies to the target sample."
#' )
#' bpe_eval_subset(design, data.frame(inactive = c(TRUE, FALSE)))
#' @export
bpe_design <- function(name,
                       subset,
                       rationale,
                       variables_used = NULL,
                       subset_type = NULL,
                       pre_specified = TRUE,
                       transportability_rationale = NULL,
                       notes = NULL) {
  if (!is.character(name) || length(name) != 1 || !nzchar(trimws(name))) {
    stop("`name` must be a non-empty character scalar.")
  }
  if (missing(subset)) {
    stop("`subset` must be supplied.")
  }
  if (!is.character(rationale) || length(rationale) != 1) {
    stop("`rationale` must be a character scalar.")
  }
  if (!is.logical(pre_specified) || length(pre_specified) != 1 || is.na(pre_specified)) {
    stop("`pre_specified` must be TRUE or FALSE.")
  }

  subset_kind <- .bpe_subset_kind(subset)
  if (is.null(variables_used)) {
    variables_used <- .bpe_infer_variables(subset, subset_kind = subset_kind)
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
    subset = subset,
    rationale = rationale,
    variables_used = variables_used,
    subset_type = subset_type,
    pre_specified = pre_specified,
    transportability_rationale = transportability_rationale,
    notes = notes,
    subset_kind = subset_kind,
    created_at = Sys.time(),
    call = match.call()
  )
  class(out) <- "spliv_bpe_design"
  out
}

.bpe_subset_kind <- function(subset) {
  if (inherits(subset, "formula")) {
    if (length(subset) != 2) {
      stop("`subset` formulas for `bpe_design()` must be one-sided, e.g. `~ inactive_region`.")
    }
    return("formula")
  }
  if (is.function(subset)) {
    return("function")
  }
  if (is.logical(subset)) {
    return("logical")
  }
  if (is.character(subset) && length(subset) == 1 && nzchar(trimws(subset))) {
    return("column")
  }
  stop(
    "`subset` must be a one-sided formula, a function(data), a logical vector, ",
    "or a character string naming a logical column."
  )
}

.bpe_infer_variables <- function(subset, subset_kind = .bpe_subset_kind(subset)) {
  if (identical(subset_kind, "formula")) {
    return(all.vars(subset))
  }
  if (identical(subset_kind, "column")) {
    return(as.character(subset))
  }
  NULL
}

.bpe_design_variables <- function(design) {
  vars <- design$variables_used %||% .bpe_infer_variables(design$subset, subset_kind = design$subset_kind)
  if (is.null(vars)) {
    return(character(0))
  }
  unique(as.character(vars))
}

.bpe_eval_formula_subset <- function(formula, data) {
  expr <- formula[[2L]]
  eval(expr, envir = data, enclos = environment(formula) %||% globalenv())
}

.bpe_eval_function_subset <- function(fun, data) {
  fun(data)
}

.bpe_eval_column_subset <- function(col_name, data) {
  if (!col_name %in% names(data)) {
    stop("Subset column `", col_name, "` was not found in `data`.")
  }
  data[[col_name]]
}

# Subset values on the full data, missing values kept ---------------------------
.bpe_subset_values <- function(design, data, max_na_share = 0.05) {
  raw <- tryCatch(
    switch(design$subset_kind,
      formula = .bpe_eval_formula_subset(design$subset, data),
      "function" = .bpe_eval_function_subset(design$subset, data),
      logical = design$subset,
      column = .bpe_eval_column_subset(design$subset, data),
      stop("Unsupported subset kind: ", design$subset_kind)
    ),
    error = function(e) {
      stop("Failed to evaluate BPE subset `", design$name, "`: ", conditionMessage(e), call. = FALSE)
    }
  )
  if (!is.logical(raw)) {
    stop("BPE subset `", design$name, "` must evaluate to a logical vector.")
  }
  if (length(raw) != nrow(data)) {
    stop("BPE subset `", design$name, "` returned length ", length(raw), " but `data` has ", nrow(data), " rows.")
  }
  if (all(is.na(raw))) {
    stop("BPE subset `", design$name, "` evaluated to all `NA`.")
  }
  if (mean(is.na(raw)) > max_na_share) {
    stop("BPE subset `", design$name, "` produced too many `NA` values (",
         sprintf("%.1f%%", 100 * mean(is.na(raw))), ").")
  }
  as.logical(raw)
}

#' Evaluate a Confirmatory BPE Subset
#'
#' Evaluates a `bpe_design()` object on a data frame and returns the resulting
#' logical indicator.
#'
#' @param design A `bpe_design()` object.
#' @param data Data frame used for evaluation.
#' @param max_na_share Maximum allowable share of `NA` values in the subset
#'   indicator before evaluation fails. The default is `0.05`.
#'
#' @return A logical vector of length `nrow(data)`.
#' @examples
#' design <- bpe_design("Inactive", ~ inactive,
#'   rationale = "The treatment channel is absent.")
#' bpe_eval_subset(design, data.frame(inactive = c(TRUE, FALSE)))
#' @export
bpe_eval_subset <- function(design, data, max_na_share = 0.05) {
  if (!inherits(design, "spliv_bpe_design")) {
    stop("`design` must inherit from class `spliv_bpe_design`.")
  }
  if (!is.data.frame(data)) {
    stop("`data` must be a data frame.")
  }
  if (!is.numeric(max_na_share) || length(max_na_share) != 1 || !is.finite(max_na_share) ||
      max_na_share < 0 || max_na_share > 1) {
    stop("`max_na_share` must be a number between 0 and 1.")
  }

  raw <- tryCatch(
    {
      if (identical(design$subset_kind, "formula")) {
        .bpe_eval_formula_subset(design$subset, data)
      } else if (identical(design$subset_kind, "function")) {
        .bpe_eval_function_subset(design$subset, data)
      } else if (identical(design$subset_kind, "logical")) {
        design$subset
      } else if (identical(design$subset_kind, "column")) {
        .bpe_eval_column_subset(design$subset, data)
      } else {
        stop("Unsupported subset kind: ", design$subset_kind)
      }
    },
    error = function(e) {
      stop("Failed to evaluate BPE subset `", design$name, "`: ", conditionMessage(e), call. = FALSE)
    }
  )

  if (!is.logical(raw)) {
    stop("BPE subset `", design$name, "` must evaluate to a logical vector.")
  }
  if (length(raw) != nrow(data)) {
    stop(
      "BPE subset `", design$name, "` returned length ", length(raw),
      " but `data` has ", nrow(data), " rows."
    )
  }

  na_idx <- is.na(raw)
  na_share <- mean(na_idx)
  if (all(na_idx)) {
    stop("BPE subset `", design$name, "` evaluated to all `NA`.")
  }
  if (na_share > max_na_share) {
    stop(
      "BPE subset `", design$name, "` produced too many `NA` values (",
      sprintf("%.1f%%", 100 * na_share), ")."
    )
  }

  warnings <- character(0)
  if (any(na_idx)) {
    warnings <- c(
      warnings,
      paste0(
        "Subset `", design$name, "` produced ", sum(na_idx),
        " `NA` value(s); those rows were treated as FALSE during BPE evaluation."
      )
    )
    raw[na_idx] <- FALSE
  }

  if (all(raw)) {
    stop("BPE subset `", design$name, "` selected all observations.")
  }
  if (!any(raw)) {
    stop("BPE subset `", design$name, "` selected no observations.")
  }

  structure(as.logical(raw), bpe_warnings = warnings, bpe_na_share = na_share)
}

.bpe_require_confirmatory_design <- function(design) {
  if (!inherits(design, "spliv_bpe_design")) {
    stop("Confirmatory BPE requires a `bpe_design()` object.")
  }
  if (!isTRUE(design$pre_specified)) {
    stop("Confirmatory BPE requires `pre_specified = TRUE` in `bpe_design()`.")
  }
  if (!is.character(design$rationale) || !nzchar(trimws(design$rationale))) {
    stop("Confirmatory BPE requires a non-empty `rationale` in `bpe_design()`.")
  }
  if (identical(design$subset_kind, "function") && !length(.bpe_design_variables(design))) {
    stop(
      "Function-based BPE designs must provide `variables_used` so the subset ",
      "definition can be audited for confirmatory use."
    )
  }
  invisible(design)
}

.bpe_residualize_vector <- function(vec, W_sub, fe_present) {
  vec <- as.numeric(vec)
  W_sub <- if (is.null(W_sub)) {
    matrix(0, nrow = length(vec), ncol = 0)
  } else {
    as.matrix(W_sub)
  }

  if (!ncol(W_sub)) {
    if (fe_present) {
      return(vec)
    }
    return(vec - mean(vec))
  }

  X <- W_sub
  if (!fe_present) {
    X <- cbind("(Intercept)" = 1, X)
  }
  fit <- .ols_fit_fast(vec, X)
  fit$resid
}

.bpe_residualized_sd <- function(Z_sub, W_sub, z_name, fe_present) {
  z_resid <- .bpe_residualize_vector(Z_sub[, z_name, drop = TRUE], W_sub = W_sub, fe_present = fe_present)
  stats::sd(as.numeric(z_resid))
}

.bpe_residualized_sd_from_vector <- function(vec, W_sub, fe_present) {
  vec_resid <- .bpe_residualize_vector(vec, W_sub = W_sub, fe_present = fe_present)
  stats::sd(as.numeric(vec_resid))
}

.first_stage_diag <- function(x_vec, Z_sub, W_sub, z_names, fe_present) {
  if (length(z_names) != 1) {
    stop("Legacy first-stage diagnostics currently support exactly one instrument.")
  }
  diag_obj <- .bpe_first_stage_diagnostics(
    main_var = x_vec,
    Z_sub = Z_sub,
    W_sub = W_sub,
    z_name = z_names[[1]],
    fe_present = fe_present,
    vcov = "iid",
    cluster_id = NULL,
    level = 0.95
  )
  list(
    var_z = stats::setNames(stats::var(as.numeric(Z_sub[, z_names[[1]], drop = TRUE])), z_names),
    pi_hat = diag_obj$coefficient,
    f_stat = diag_obj$f_statistic,
    q = length(z_names),
    n = length(x_vec)
  )
}

.bpe_design_audit <- function(design, parsed, z_name) {
  vars_used <- .bpe_design_variables(design)
  x_names <- setdiff(colnames(parsed$X), "(Intercept)")
  z_names <- setdiff(colnames(parsed$Z), "(Intercept)")
  y_name <- all.vars(parsed$main_formula[[2L]])

  expr_text <- paste(deparse(design$subset), collapse = " ")
  lower_text <- tolower(expr_text)
  diagnostic_hit <- grepl("fitted|resid|residual|first_stage|f_stat|diagnostic|hatvalue|cooks", lower_text)

  warnings <- character(0)
  if (any(y_name %in% vars_used)) {
    warnings <- c(
      warnings,
      paste0(
        "The BPE subset design references outcome variable `",
        paste(intersect(y_name, vars_used), collapse = "`, `"),
        "`. Confirmatory BPE subsets should not be defined using outcomes."
      )
    )
  }
  uses_endogenous <- intersect(vars_used, x_names)
  if (length(uses_endogenous)) {
    warnings <- c(
      warnings,
      paste0(
        "The BPE subset design references endogenous regressor(s): ",
        paste(uses_endogenous, collapse = ", "),
        ". Confirmatory designs should justify this choice carefully."
      )
    )
  }
  uses_instrument <- intersect(vars_used, z_names)
  if (length(uses_instrument)) {
    warnings <- c(
      warnings,
      paste0(
        "The BPE subset design references instrument variable(s): ",
        paste(uses_instrument, collapse = ", "),
        ". This audit warning does not by itself invalidate the design, but it should be justified."
      )
    )
  }
  if (diagnostic_hit) {
    warnings <- c(
      warnings,
      "The BPE subset definition appears to reference fitted-model diagnostics; confirmatory BPE should avoid data-driven subset construction."
    )
  }

  list(
    variables_used = vars_used,
    uses_outcome = any(y_name %in% vars_used),
    uses_endogenous = uses_endogenous,
    uses_instrument = uses_instrument,
    diagnostic_hit = diagnostic_hit,
    warnings = unique(warnings),
    expression = expr_text,
    instrument = z_name
  )
}

#' Validate a Confirmatory BPE Design
#'
#' Runs the joint BPE diagnostics for a pre-specified design without fitting
#' the final model: the first stage inside and outside the subset, the
#' first-stage F statistic for their difference, an Anderson-Rubin interval for
#' the treatment effect, the subset's first stage as a share of the full-sample
#' first stage, the full-sample IV estimate, and the eligibility checks. See
#' [spliv()] for the joint BPE model.
#'
#' @inheritParams spliv
#' @param design A `bpe_design()` object.
#' @param level Confidence level for the reported intervals.
#'
#' @return An object of class `"spliv_bpe_validation"`.
#' @examples
#' set.seed(2)
#' d <- data.frame(z = rnorm(400), inactive = rep(c(TRUE, FALSE), each = 200))
#' d$x <- ifelse(d$inactive, 0, 1) * d$z + rnorm(400)
#' d$y <- 0.5 * d$x + 0.2 * d$z + rnorm(400)
#' design <- bpe_design("Inactive", ~ inactive,
#'   rationale = "The treatment channel is absent.",
#'   transportability_rationale = "The direct-effect mechanism applies to the target sample.")
#' bpe_validate_design(y ~ x | z, d, design, vcov = "hc1", bpe_min_n_S = 100)
#' @export
bpe_validate_design <- function(formula,
                                data,
                                design,
                                fe = NULL,
                                fe_engine = c("fixest", "lfe"),
                                vcov = c("iid", "hc1", "cluster"),
                                cluster = NULL,
                                bpe_nuisance = c("by_subset", "shared"),
                                bpe_min_n_S = 200,
                                bpe_min_clusters_S = 30,
                                bpe_min_varZ_S = 1e-6,
                                bpe_equiv_ratio = 0.2,
                                level = 0.95,
                                scale_instrument = c("residual_sd", "none")) {
  if (!inherits(design, "spliv_bpe_design")) {
    stop("`design` must be a `bpe_design()` object.")
  }
  prepared <- .spliv_impl(
    formula = formula,
    data = data,
    fe = fe,
    fe_engine = fe_engine,
    vcov = vcov,
    cluster = cluster,
    method = "bpe",
    bpe_design = design,
    bpe_nuisance = bpe_nuisance,
    bpe_min_n_S = bpe_min_n_S,
    bpe_min_clusters_S = bpe_min_clusters_S,
    bpe_min_varZ_S = bpe_min_varZ_S,
    bpe_equiv_ratio = bpe_equiv_ratio,
    scale_instrument = scale_instrument,
    grid = list(level = level),
    .prepare_only = TRUE
  )
  prepared$bpe_diagnostics
}
