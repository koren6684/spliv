.trim_ws <- function(x) gsub("^\\s+|\\s+$", "", x)

`%||%` <- function(x, y) {
  if (is.null(x)) y else x
}

.iv_parse <- function(formula, data, extra_vars = character(0)) {
  ftxt <- paste(deparse(formula), collapse = " ")
  parts <- strsplit(ftxt, "\\|", fixed = FALSE)[[1]]
  if (length(parts) != 2) {
    stop("Formula must be of the form: y ~ X | Z")
  }

  main_f <- stats::as.formula(.trim_ws(parts[1]))
  inst_f <- stats::as.formula(paste("~", .trim_ws(parts[2])))
  # Transformations in the formula (log(y), I(x^2), user functions) are
  # evaluated where the formula was written.
  env <- environment(formula) %||% parent.frame()
  environment(main_f) <- env
  environment(inst_f) <- env
  if (length(main_f) != 3L) {
    stop("Formula must have an outcome on the left-hand side: y ~ X | Z")
  }

  vars_all <- unique(c(all.vars(main_f), all.vars(inst_f), extra_vars))
  missing_vars <- setdiff(vars_all, names(data))
  if (length(missing_vars) > 0) {
    stop(
      "These variables are referenced in the formula but not found in `data`: ",
      paste(missing_vars, collapse = ", ")
    )
  }

  mf_all <- data[, vars_all, drop = FALSE]
  keep <- stats::complete.cases(mf_all)
  if (!any(keep)) {
    stop("After listwise deletion (complete.cases), no rows remain.")
  }
  mf_all <- mf_all[keep, , drop = FALSE]

  # The outcome is the evaluated left-hand side, so log(y) is fitted as log(y).
  y <- eval(main_f[[2L]], mf_all, env)
  if (!is.numeric(y) && !is.logical(y)) {
    stop("The outcome `", paste(deparse(main_f[[2L]]), collapse = " "),
         "` must evaluate to a numeric vector.")
  }
  y <- as.numeric(y)
  if (length(y) != nrow(mf_all)) {
    stop("The outcome `", paste(deparse(main_f[[2L]]), collapse = " "),
         "` must evaluate to one value per row of `data`.")
  }
  finite_y <- is.finite(y)
  if (!all(finite_y)) {
    if (!any(finite_y)) {
      stop("The outcome `", paste(deparse(main_f[[2L]]), collapse = " "),
           "` is not finite in any row.")
    }
    message(
      sum(!finite_y), " observation(s) removed because the outcome `",
      paste(deparse(main_f[[2L]]), collapse = " "), "` is not finite (NA, NaN or Inf)."
    )
    keep[which(keep)[!finite_y]] <- FALSE
    mf_all <- mf_all[finite_y, , drop = FALSE]
    y <- y[finite_y]
  }
  X <- stats::model.matrix(stats::delete.response(stats::terms(main_f)), data = mf_all)
  Z <- stats::model.matrix(stats::terms(inst_f), data = mf_all)

  # The instruments mirror the outcome equation's intercept: added when the
  # outcome equation has one, removed when it is suppressed (y ~ x - 1 | z).
  if ("(Intercept)" %in% colnames(X) && !"(Intercept)" %in% colnames(Z)) {
    Z <- cbind("(Intercept)" = 1, Z)
  } else if (!"(Intercept)" %in% colnames(X) && "(Intercept)" %in% colnames(Z)) {
    Z <- Z[, colnames(Z) != "(Intercept)", drop = FALSE]
  }

  list(
    y = as.numeric(y),
    X = as.matrix(X),
    Z = as.matrix(Z),
    n = length(y),
    k = ncol(X),
    m = ncol(Z),
    coef_names = colnames(X),
    inst_names = colnames(Z),
    keep = keep,
    data_cc = mf_all,
    main_formula = main_f,
    inst_formula = inst_f
  )
}
