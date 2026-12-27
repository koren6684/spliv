## Estimation sample and design
##
## Every function starts from the same object. The outcome, the treatments and
## the excluded instruments are net of the controls and fixed effects, so 2SLS
## on what remains gives the estimates and standard errors of the full model.

iv_design <- function(formula, data, fe = NULL, vcov = "iid", cluster = NULL, bpe = NULL) {
  if (!is.data.frame(data)) {
    stop("`data` must be a data frame.")
  }
  model <- split_formula(formula)
  vars <- unique(c(all.vars(model$outcome), all.vars(model$instruments)))
  check_columns(vars, data)

  # Rows with complete data on everything the model uses
  fe_ids <- fixed_effect_ids(fe, data)
  errors <- error_structure(vcov, cluster, data)
  in_subset <- if (!is.null(bpe)) bpe_subset(bpe, data)
  used <- Filter(Negate(is.null), list(data[vars], fe_ids, errors$data, in_subset))
  complete <- do.call(stats::complete.cases, used)
  y <- as.numeric(eval(model$outcome[[2L]], data, environment(formula)))
  if (length(y) != nrow(data)) {
    stop("The outcome must have one value per row of `data`.")
  }
  if (any(complete & !is.finite(y))) {
    message(sum(complete & !is.finite(y)), " row(s) dropped because the outcome is not finite.")
  }
  rows <- which(complete & is.finite(y))
  if (!length(rows)) {
    stop("No complete rows remain.")
  }
  sample <- droplevels(data[rows, vars, drop = FALSE])
  y <- y[rows]
  X <- stats::model.matrix(stats::delete.response(stats::terms(model$outcome)), sample)
  Z <- stats::model.matrix(model$instruments, sample)
  if (nrow(X) != length(y) || nrow(Z) != length(y) || !all(is.finite(X)) || !all(is.finite(Z))) {
    stop("A transformation in `formula` gives values that are not finite.")
  }
  fe_ids <- fe_ids[rows, , drop = FALSE]
  in_subset <- in_subset[rows]

  # Treatments are only on the left of `|`, excluded instruments only on the right
  controls <- intersect(colnames(X), colnames(Z))
  intercept <- "(Intercept)" %in% colnames(X) && is.null(fe)
  W <- X[, setdiff(controls, "(Intercept)"), drop = FALSE]
  if (intercept) {
    W <- cbind("(Intercept)" = 1, W)
  }
  raw_X <- X[, setdiff(colnames(X), c(colnames(Z), "(Intercept)")), drop = FALSE]
  raw_Z <- Z[, setdiff(colnames(Z), c(colnames(X), "(Intercept)")), drop = FALSE]
  if (!ncol(raw_X) || !ncol(raw_Z)) {
    stop("`formula` needs a treatment to the left of `|` and an excluded instrument to the right.")
  }

  # A BPE design estimates the controls and fixed effects separately in the
  # subset and outside it
  if (!is.null(bpe)) {
    if (ncol(raw_X) != 1L || ncol(raw_Z) != 1L) {
      stop("A BPE design needs one treatment and one excluded instrument.")
    }
    if (length(unique(in_subset)) < 2L) {
      stop("The BPE subset `", bpe$name, "` must contain some of the sample, but not all of it.")
    }
    if (ncol(W)) {
      W <- cbind(W * in_subset, W * !in_subset)
      colnames(W) <- make.unique(colnames(W))
    }
    fe_ids[] <- lapply(fe_ids, function(id) interaction(id, in_subset, drop = TRUE))
  }

  nuisance <- nuisance_terms(W, fe_ids)
  if (length(nuisance$dropped) && is.null(bpe)) {
    warning("Dropped controls that are collinear with other controls or the fixed effects: ",
            paste(nuisance$dropped, collapse = ", "), call. = FALSE)
  }
  raw <- list(y = y, X = raw_X, Z = raw_Z, W = W)
  y <- net_of(cbind(y), nuisance)[, 1]
  X <- net_of(raw_X, nuisance)
  Z <- net_of(raw_Z, nuisance)
  check_variation(X, raw_X, "treatment")
  check_variation(Z, raw_Z, "instrument")
  if (qr(X)$rank < ncol(X)) {
    stop("The treatments are collinear.")
  }
  collinear <- redundant_columns(Z)
  if (length(collinear)) {
    warning("Dropped collinear instruments: ", paste(collinear, collapse = ", "), call. = FALSE)
    Z <- Z[, setdiff(colnames(Z), collinear), drop = FALSE]
  }
  if (ncol(Z) < ncol(X)) {
    stop("The model has ", ncol(X), " treatments but only ", ncol(Z), " excluded instruments.")
  }

  design <- list(
    y = y, X = X, Z = Z, channel = Z, sd_z = apply(Z, 2, stats::sd), sd_y = stats::sd(y),
    n = length(y), rows = rows, data = data[rows, , drop = FALSE], raw = raw,
    nuisance = nuisance, n_fe = count_fixed_effects(fe_ids, errors$type, errors$data[rows, ]),
    errors = align_errors(errors, rows)
  )
  if (!is.null(bpe)) {
    design <- bpe_joint_design(design, bpe, in_subset)
  }
  fit_2sls(design)
}

check_columns <- function(columns, data) {
  missing <- setdiff(columns, names(data))
  if (length(missing)) {
    stop("Not found in `data`: ", paste(missing, collapse = ", "), call. = FALSE)
  }
}

# y ~ x + w | z + w becomes y ~ x + w and ~ z + w
split_formula <- function(formula) {
  is_bar <- function(e) is.call(e) && identical(e[[1L]], as.name("|"))
  if (!inherits(formula, "formula") || length(formula) != 3L || !is_bar(formula[[3L]]) ||
      is_bar(formula[[3L]][[2L]])) {
    stop("`formula` must have the form y ~ x + w | z + w.")
  }
  env <- environment(formula)
  list(
    outcome = stats::as.formula(call("~", formula[[2L]], formula[[3L]][[2L]]), env),
    instruments = stats::as.formula(call("~", formula[[3L]][[3L]]), env)
  )
}

# One column of ids per term of `fe`; a^b is the interaction of a and b
fixed_effect_ids <- function(fe, data) {
  if (is.null(fe)) {
    return(NULL)
  }
  if (!inherits(fe, "formula") || length(fe) != 2L) {
    stop("`fe` must be a one-sided formula such as ~ unit + year.")
  }
  check_columns(all.vars(fe), data)
  terms_of <- function(e) if (is.call(e) && identical(e[[1L]], as.name("+"))) c(terms_of(e[[2L]]), terms_of(e[[3L]])) else list(e)
  id <- function(e) {
    if (is.call(e) && identical(e[[1L]], as.name("^"))) {
      return(interaction(id(e[[2L]]), id(e[[3L]]), drop = TRUE))
    }
    eval(e, data, environment(fe))
  }
  terms <- terms_of(fe[[2L]])
  ids <- lapply(terms, id)
  names(ids) <- vapply(terms, function(e) paste(deparse(e), collapse = ""), "")
  as.data.frame(ids, optional = TRUE)
}

# Controls net of the fixed effects, as a QR decomposition
nuisance_terms <- function(W, fe_ids) {
  net <- if (is.null(fe_ids) || !ncol(W)) W else fixest::demean(W, fe_ids)
  gone <- if (is.null(fe_ids)) character(0) else colnames(W)[!varies(net, W)]
  net <- net[, setdiff(colnames(net), gone), drop = FALSE]
  gone <- c(gone, redundant_columns(net))
  net <- net[, setdiff(colnames(net), gone), drop = FALSE]
  list(fe_ids = fe_ids, W = net, qr = if (ncol(net)) qr(net), dropped = gone)
}

# Residuals after the fixed effects and controls
net_of <- function(M, nuisance) {
  if (!is.null(nuisance$fe_ids)) {
    M <- fixest::demean(M, nuisance$fe_ids)
  }
  if (!is.null(nuisance$qr)) {
    M <- qr.resid(nuisance$qr, M)
  }
  M
}

# Is there variation left, relative to the original variable?
varies <- function(net, raw, tol = 1e-10) {
  apply(net, 2, stats::var) > tol * apply(raw, 2, stats::var)
}

check_variation <- function(net, raw, role) {
  gone <- colnames(raw)[!varies(net, raw)]
  if (length(gone)) {
    stop("No variation is left in the ", role, " ", paste(gone, collapse = ", "),
         " after accounting for the controls and fixed effects.", call. = FALSE)
  }
}

redundant_columns <- function(M) {
  if (!ncol(M)) {
    return(character(0))
  }
  q <- qr(M)
  colnames(M)[q$pivot[seq_len(ncol(M)) > q$rank]]
}

# Number of fixed-effect parameters, as counted by fixest: the levels of every
# dimension, minus one for each dimension after the first. With clustered
# errors, dimensions nested in the clusters are not counted.
count_fixed_effects <- function(fe_ids, type, cluster_ids) {
  if (is.null(fe_ids)) {
    return(0)
  }
  levels <- vapply(fe_ids, function(id) length(unique(id)), 0)
  count <- sum(levels) - (length(levels) - 1)
  if (type == "cluster") {
    nested <- vapply(fe_ids, function(id) {
      pairs <- unique(data.frame(id, cluster_ids))
      !anyDuplicated(pairs$id)
    }, NA)
    count <- if (all(nested)) 1 else max(1, count - sum(levels[nested] - 1))
  }
  count
}

# 2SLS on the residualized columns. Column j of P holds the weights with which
# the outcome enters estimate j: beta = P'y.
fit_2sls <- function(design) {
  X <- design$X
  Z <- design$Z
  fitted_X <- Z %*% solve(crossprod(Z), crossprod(Z, X))
  bread <- tryCatch(solve(crossprod(fitted_X)), error = function(e) {
    stop("The instruments do not move the treatment, so the estimate is not defined.", call. = FALSE)
  })
  design$P <- fitted_X %*% bread
  design$beta <- drop(crossprod(design$P, design$y))
  design$resid <- drop(design$y - X %*% design$beta)
  design$n_controls <- ncol(design$nuisance$W) + design$n_fe
  design$first_stage <- first_stage(design)
  design
}

# F statistic of the excluded instruments for each treatment
first_stage <- function(design) {
  Z <- design$Z
  bread <- solve(crossprod(Z))
  scale <- small_sample(design$errors, design$n, ncol(Z) + design$n_controls)
  stat <- apply(design$X, 2, function(x) {
    b <- bread %*% crossprod(Z, x)
    e <- drop(x - Z %*% b)
    V <- if (design$errors$type == "iid") sum(e^2) * bread else bread %*% meat(Z * e, design$errors) %*% bread
    drop(crossprod(b, solve(scale * V, b))) / ncol(Z)
  })
  data.frame(treatment = colnames(design$X), F = unname(stat))
}
