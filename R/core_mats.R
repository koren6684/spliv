.safe_solve <- function(A, B = NULL) {
  if (is.null(B)) {
    return(qr.solve(A, diag(nrow(A))))
  }
  qr.solve(A, B)
}

# A column is constant when its variance is negligible relative to its mean
# square, so a variable's units do not decide whether it is kept.
.drop_intercept_and_constants <- function(M, tol = 1e-10) {
  if (is.null(M)) {
    return(NULL)
  }
  M <- as.matrix(M)
  keep <- rep(TRUE, ncol(M))
  if (!is.null(colnames(M))) {
    keep[colnames(M) == "(Intercept)"] <- FALSE
  }
  vars <- apply(M, 2, function(x) stats::var(as.numeric(x)))
  scale <- colMeans(M^2)
  keep[is.na(vars) | vars <= tol * scale] <- FALSE
  if (!any(keep)) {
    return(matrix(0, nrow = nrow(M), ncol = 0, dimnames = list(NULL, character(0))))
  }
  M[, keep, drop = FALSE]
}

# Columns left without variation by demeaning, relative to their variance
# before it ---------------------------------------------------------------------
.absorbed_columns <- function(M_raw, M_dm, tol = 1e-10) {
  if (is.null(M_raw) || !NCOL(M_raw)) {
    return(character(0))
  }
  v_raw <- apply(as.matrix(M_raw), 2, stats::var)
  v_dm <- apply(as.matrix(M_dm), 2, stats::var)
  colnames(M_raw)[!(v_dm > tol * v_raw)]
}

# Collinear columns and identification ----------------------------------------
# Controls (columns in both X and Z) come first, so a column collinear with
# the controls is reported as the treatment or the instrument it is.
.resolve_collinearity <- function(X, Z, singular_ok = FALSE) {
  notes <- character(0)
  cols <- list()
  ctrl <- intersect(colnames(X), colnames(Z))
  endo <- setdiff(colnames(X), ctrl)
  excl <- setdiff(colnames(Z), ctrl)

  redundant <- function(M) {
    if (!ncol(M)) return(character(0))
    q <- qr(M)
    if (q$rank == ncol(M)) character(0) else colnames(M)[q$pivot[(q$rank + 1L):ncol(M)]]
  }

  red_x <- redundant(X[, c(ctrl, endo), drop = FALSE])
  if (any(red_x %in% endo)) {
    stop(
      "The treatment ", paste(sprintf("`%s`", intersect(red_x, endo)), collapse = ", "),
      " is collinear with the controls, the fixed effects or another treatment."
    )
  }
  if (length(red_x)) {
    notes <- c(notes, paste0(
      "Dropped control(s) collinear with other controls or the fixed effects: ",
      paste(sprintf("`%s`", red_x), collapse = ", "), "."
    ))
    cols <- c(cols, list(red_x))
    ctrl <- setdiff(ctrl, red_x)
  }

  red_z <- redundant(Z[, c(ctrl, excl), drop = FALSE])
  if (length(red_z)) {
    notes <- c(notes, paste0(
      "Dropped instrument(s) collinear with the controls, the fixed effects or another instrument: ",
      paste(sprintf("`%s`", red_z), collapse = ", "), "."
    ))
    cols <- c(cols, list(red_z))
    excl <- setdiff(excl, red_z)
  }
  if (length(excl) < length(endo)) {
    stop(
      "The model is not identified: ", length(endo), " treatment(s) (",
      paste(sprintf("`%s`", endo), collapse = ", "), ") but ", length(excl),
      " excluded instrument(s)", if (length(excl)) paste0(" (", paste(sprintf("`%s`", excl), collapse = ", "), ")") else "",
      if (length(red_z)) paste0(" after dropping ", paste(sprintf("`%s`", red_z), collapse = ", "),
                                ", collinear with the controls or the fixed effects") else "",
      ". Each treatment needs an instrument that is not also a regressor."
    )
  }

  # Keep the columns in the order the formula gave them
  X <- X[, colnames(X) %in% c(ctrl, endo), drop = FALSE]
  Z <- Z[, colnames(Z) %in% c(ctrl, excl), drop = FALSE]
  if (!singular_ok && length(endo) && qr(crossprod(Z, X))$rank < ncol(X)) {
    .stop_singular_first_stage()
  }
  list(X = X, Z = Z, notes = notes, cols = cols)
}

.stop_singular_first_stage <- function() {
  stop(structure(
    class = c("spliv_singular_first_stage", "error", "condition"),
    list(message = paste(
      "The instruments barely move the treatment: the first stage is numerically singular,",
      "so the IV estimate is not defined."
    ), call = NULL)
  ))
}

.prepare_iv_2sls_design <- function(X, Z,
                                    vcov = c("hc1", "hc0", "iid", "cluster", "conley"),
                                    cluster_id = NULL,
                                    df_fe = 0) {
  vcov <- match.arg(tolower(vcov), c("hc1", "hc0", "iid", "cluster", "conley"))
  X <- as.matrix(X)
  Z <- as.matrix(Z)

  n <- nrow(X)
  k <- ncol(X)
  ZZinv <- tryCatch(.safe_solve(crossprod(Z)), error = function(e) {
    stop("The instruments and controls are collinear.", call. = FALSE)
  })
  XZ <- crossprod(X, Z)
  XPZX <- XZ %*% ZZinv %*% t(XZ)
  bread <- tryCatch(.safe_solve(XPZX), error = function(e) .stop_singular_first_stage())
  # beta = H Z'y; the clustered and robust variances are H meat_Z H'.
  H <- bread %*% XZ %*% ZZinv

  cluster_factor <- NULL
  cluster_count <- NULL
  if (identical(vcov, "conley")) {
    # The prepared Conley kernel travels in the cluster slot (R/conley.R).
    if (!inherits(cluster_id, "spliv_conley_kernel")) {
      stop("vcov = 'conley' requires a prepared Conley kernel.")
    }
    cluster_factor <- cluster_id
  }
  if (identical(vcov, "cluster")) {
    if (is.null(cluster_id)) {
      stop("vcov='cluster' requires cluster_id.")
    }
    cluster_factor <- as.factor(cluster_id)
    cluster_count <- nlevels(cluster_factor)
    if (cluster_count < 2) {
      stop("Need at least 2 clusters for cluster vcov.")
    }
  }

  structure(
    list(
      X = X,
      Z = Z,
      n = n,
      k = k,
      # Parameters for the small-sample corrections: the coefficients plus the
      # fixed effects absorbed by demeaning (see .fe_df_count()).
      df_k = k + as.numeric(df_fe %||% 0),
      ZZinv = ZZinv,
      XZ = XZ,
      XPZX = XPZX,
      bread = bread,
      H = H,
      vcov = vcov,
      cluster_id = cluster_factor,
      cluster_count = cluster_count
    ),
    class = "spliv_prepared_iv_design"
  )
}

.iv_2sls_mats <- function(y, X, Z,
                          vcov = c("hc1", "hc0", "iid", "cluster", "conley"),
                          cluster_id = NULL,
                          prepared_design = NULL,
                          df_fe = 0) {
  vcov <- match.arg(tolower(vcov), c("hc1", "hc0", "iid", "cluster", "conley"))

  y <- as.numeric(y)
  if (is.null(prepared_design)) {
    prepared_design <- .prepare_iv_2sls_design(
      X = X,
      Z = Z,
      vcov = vcov,
      cluster_id = cluster_id,
      df_fe = df_fe
    )
  } else if (!inherits(prepared_design, "spliv_prepared_iv_design")) {
    stop("`prepared_design` must be an internal prepared IV design.")
  }

  X <- prepared_design$X
  Z <- prepared_design$Z
  n <- prepared_design$n
  k <- prepared_design$df_k %||% prepared_design$k
  ZZinv <- prepared_design$ZZinv
  XZ <- prepared_design$XZ
  XPZX <- prepared_design$XPZX
  bread <- prepared_design$bread
  if (length(y) != n) {
    stop("Prepared IV design and outcome have different numbers of observations.")
  }
  if (!identical(vcov, prepared_design$vcov)) {
    stop("Prepared IV design covariance type does not match `vcov`.")
  }

  ZY <- crossprod(Z, y)

  beta <- as.numeric(.safe_solve(XPZX, XZ %*% ZZinv %*% ZY))
  u <- as.numeric(y - X %*% beta)

  if (vcov == "iid") {
    s2 <- sum(u^2) / max(1, n - k)
    V <- s2 * bread
    return(list(beta = beta, vcov = V, resid = u, XZ = XZ, ZZinv = ZZinv, XPZX = XPZX))
  }

  # Robust, clustered, and Conley variances: H meat_Z H', where meat_Z is the
  # dependence-weighted cross-product of the instrument scores Z_i u_i.
  dep <- prepared_design$cluster_id
  meat_Z <- .dep_factor(vcov, n, k, dep) * .dep_cross(Z * u, Z * u, vcov, dep)
  middle <- XZ %*% ZZinv %*% meat_Z %*% ZZinv %*% t(XZ)
  V <- bread %*% middle %*% bread
  psd_repaired <- FALSE
  if (identical(vcov, "conley")) {
    psd_repaired <- !.psd_ok(V)
    V <- .psd_fix(V)
  }
  list(beta = beta, vcov = V, resid = u, XZ = XZ, ZZinv = ZZinv, XPZX = XPZX,
       psd_repaired = psd_repaired)
}

.sp_ltz_mats <- function(y, X, Z, mu, Omega,
                        level = 0.95,
                        vcov = c("hc1", "hc0", "iid", "cluster"),
                        cluster_id = NULL,
                        coef_names = colnames(X),
                        inst_names = colnames(Z),
                        direct_effect = NULL,
                        direct_effect_names = NULL,
                        prepared_design = NULL,
                        prepared_fit = NULL,
                        prepared_A = NULL,
                        df_fe = 0) {
  fit <- if (is.null(prepared_fit)) {
    .iv_2sls_mats(
      y, X, Z,
      vcov = vcov,
      cluster_id = cluster_id,
      prepared_design = prepared_design,
      df_fe = df_fe
    )
  } else {
    prepared_fit
  }

  G <- if (is.null(direct_effect)) {
    as.matrix(Z)
  } else {
    as.matrix(direct_effect)
  }
  if (nrow(G) != nrow(Z)) {
    stop("`direct_effect` must have the same number of rows as `Z`.")
  }

  if (is.null(direct_effect_names)) {
    direct_effect_names <- colnames(G)
  }
  if (is.null(direct_effect_names)) {
    direct_effect_names <- paste0("g", seq_len(ncol(G)))
  }

  mu <- as.numeric(mu)
  if (length(mu) != ncol(G)) {
    stop("`mu` length must match the number of direct-effect columns.")
  }
  if (!is.matrix(Omega)) {
    stop("`Omega` must be a matrix.")
  }
  if (nrow(Omega) != ncol(Omega) || nrow(Omega) != length(mu)) {
    stop("`Omega` must be square with dimensions length(mu) x length(mu).")
  }
  Omega <- as.matrix(Omega)

  A <- if (is.null(prepared_A)) {
    ZG <- crossprod(Z, G)
    .safe_solve(fit$XPZX, fit$XZ %*% fit$ZZinv %*% ZG)
  } else {
    as.matrix(prepared_A)
  }
  b_adj <- fit$beta - as.numeric(A %*% mu)
  A_mu <- as.numeric(A %*% mu)
  beta_shift <- as.numeric(fit$beta - b_adj)
  V_adj <- fit$vcov + A %*% Omega %*% t(A)

  z <- stats::qnorm(1 - (1 - level) / 2)
  se <- sqrt(pmax(0, diag(V_adj)))
  out <- data.frame(
    term = coef_names,
    estimate = b_adj,
    std.error = se,
    conf.low = b_adj - z * se,
    conf.high = b_adj + z * se,
    row.names = NULL
  )

  list(
    table = out,
    beta = b_adj,
    vcov = V_adj,
    beta_iv = fit$beta,
    iv_beta = fit$beta,
    iv_vcov = fit$vcov,
    mu_used = mu,
    A = A,
    A_mu = A_mu,
    beta_shift = beta_shift,
    inst_names = inst_names,
    direct_effect_names = direct_effect_names
  )
}

## ---- Closed-form sensitivity terms --------------------------------------------
##
## For an adjusted outcome y(gamma) = y - G gamma, the 2SLS estimate and its
## variance are exact functions of gamma:
##   beta(gamma)  = beta0 - A gamma,              A = H Z'G
##   u(gamma)     = u0 - E gamma,                 E = G - X A
##   var_j(gamma) = c_j * (s00_j - 2 gamma's01_j + gamma'S11_j gamma)
## where, for coefficient j, s and T are the observation-level (HC) or
## cluster-level (cluster) scores of u0 and E projected on row j of H, and c_j
## is the small-sample factor of the chosen covariance. Under "iid", the
## quadratic is the residual sum of squares and c_j = bread_jj / (n - k).
## The quadratic is the squared norm of an affine function of gamma, so its
## square root is convex. The UCI lower bound is therefore concave in gamma and
## its minimum over a box sits at a vertex; the upper bound's maximum does too.

.iv_sensitivity_terms <- function(y, X, Z, G,
                                  vcov = c("hc1", "hc0", "iid", "cluster", "conley"),
                                  cluster_id = NULL,
                                  prepared_design = NULL,
                                  df_fe = 0) {
  vcov <- match.arg(tolower(vcov), c("hc1", "hc0", "iid", "cluster", "conley"))
  if (is.null(prepared_design)) {
    prepared_design <- .prepare_iv_2sls_design(X = X, Z = Z, vcov = vcov, cluster_id = cluster_id,
                                               df_fe = df_fe)
  }
  fit0 <- .iv_2sls_mats(y, X, Z, vcov = vcov, cluster_id = cluster_id,
                        prepared_design = prepared_design)

  X <- prepared_design$X
  Z <- prepared_design$Z
  n <- prepared_design$n
  k <- prepared_design$k
  k_df <- prepared_design$df_k %||% k
  H <- prepared_design$H %||% (prepared_design$bread %*% prepared_design$XZ %*% prepared_design$ZZinv)
  G <- as.matrix(G)
  p <- ncol(G)

  A <- H %*% crossprod(Z, G)
  E <- G - X %*% A
  u0 <- fit0$resid

  s00 <- numeric(k)
  s01 <- matrix(0, k, p)
  S11 <- vector("list", k)

  if (identical(vcov, "iid")) {
    s00[] <- sum(u0^2)
    s01_all <- as.numeric(crossprod(E, u0))
    S11_all <- crossprod(E)
    for (j in seq_len(k)) {
      s01[j, ] <- s01_all
      S11[[j]] <- S11_all
    }
    cfac <- diag(prepared_design$bread) / max(1, n - k_df)
  } else if (identical(vcov, "conley")) {
    # Conley: the scores of every coefficient for u0 and each column of E,
    # jointly. Block (a, b) of Mk is the coefficient covariance contributed by
    # residual columns a and b, so V(gamma) = sum_ab g_a g_b Mk_ab with
    # g = (1, -gamma). V(0) is the covariance that LTZ uses.
    P <- Z %*% t(H)
    dep <- prepared_design$cluster_id
    R <- cbind(u0, E)
    Wk <- do.call(cbind, lapply(seq_len(p + 1L), function(a) P * R[, a]))
    Mk <- .dep_factor(vcov, n, k_df, dep) * .dep_cross(Wk, Wk, vcov, dep)
    Mk <- (Mk + t(Mk)) / 2
    for (j in seq_len(k)) {
      idx <- (seq_len(p + 1L) - 1L) * k + j
      M <- Mk[idx, idx, drop = FALSE]
      s00[j] <- M[1, 1]
      s01[j, ] <- M[-1, 1]
      S11[[j]] <- M[-1, -1, drop = FALSE]
    }
    cfac <- rep(1, k)
    # A uniform kernel need not give a positive semidefinite covariance. When
    # Mk is positive semidefinite, so is V(gamma) for every gamma and the
    # closed form holds. Otherwise V(gamma) is repaired as LTZ repairs V(0)
    # (negative eigenvalues set to zero) and the bounds are found numerically,
    # so UCI at delta = 0 equals LTZ at a zero prior.
    if (!.psd_ok(Mk)) {
      return(list(beta0 = as.numeric(fit0$beta), vcov0 = fit0$vcov, A = A,
                  cfac = cfac, s00 = s00, s01 = s01, S11 = S11,
                  numeric = TRUE, Mk = Mk, k = k, p = p))
    }
  } else {
    P <- Z %*% t(H)
    dep <- prepared_design$cluster_id
    cfac_scalar <- .dep_factor(vcov, n, k_df, dep)
    for (j in seq_len(k)) {
      # Scores of u0 and E projected on row j of H, stacked as [s_j, T_j]
      ST <- P[, j] * cbind(u0, E)
      M <- .dep_cross(ST, ST, vcov, dep)
      s00[j] <- M[1, 1]
      s01[j, ] <- M[-1, 1]
      S11[[j]] <- M[-1, -1, drop = FALSE]
    }
    cfac <- rep(cfac_scalar, k)
  }

  list(beta0 = as.numeric(fit0$beta), vcov0 = fit0$vcov, A = A,
       cfac = as.numeric(cfac), s00 = s00, s01 = s01, S11 = S11, numeric = FALSE)
}

# First-stage F statistics ------------------------------------------------------
# For each treatment, the Wald statistic that the excluded instruments' first-
# stage coefficients are zero, divided by their number, with the fit's
# variance (iid, HC1, cluster or Conley) and degrees of freedom.
.first_stage_F <- function(X, Z, vcov, cluster_id = NULL, df_fe = 0) {
  endo <- setdiff(colnames(X), colnames(Z))
  excl <- setdiff(colnames(Z), colnames(X))
  if (!length(endo) || !length(excl)) {
    return(NULL)
  }
  n <- nrow(Z)
  m <- ncol(Z)
  ZZinv <- solve(crossprod(Z))
  out <- vapply(endo, function(x_name) {
    x <- X[, x_name]
    b <- as.numeric(ZZinv %*% crossprod(Z, x))
    e <- x - as.numeric(Z %*% b)
    V <- if (identical(vcov, "iid")) {
      sum(e^2) / max(1, n - m - df_fe) * ZZinv
    } else {
      meat <- .dep_factor(vcov, n, m + df_fe, cluster_id) * .dep_cross(Z * e, Z * e, vcov, cluster_id)
      V <- ZZinv %*% meat %*% ZZinv
      if (identical(vcov, "conley")) .psd_fix(V) else V
    }
    idx <- match(excl, colnames(Z))
    bb <- b[idx]
    Vb <- V[idx, idx, drop = FALSE]
    w <- tryCatch(as.numeric(crossprod(bb, solve(Vb, bb))), error = function(e) Inf)
    w / length(excl)
  }, numeric(1))
  data.frame(treatment = endo, F = unname(out), instruments = length(excl), row.names = NULL)
}

# Repaired coefficient variances at each row of gamma (Conley, numeric mode) ----
.iv_sensitivity_var_numeric <- function(terms, gamma) {
  gamma <- matrix(gamma, ncol = terms$p)
  k <- terms$k
  out <- matrix(0, nrow(gamma), k)
  Ik <- diag(k)
  for (r in seq_len(nrow(gamma))) {
    L <- kronecker(c(1, -gamma[r, ]), Ik)
    out[r, ] <- diag(.psd_fix(crossprod(L, terms$Mk %*% L)))
  }
  pmax(out, 0)
}

# Estimate and standard error of coefficient j at each row of gamma -----------
.iv_sensitivity_eval <- function(terms, j, gamma) {
  gamma <- matrix(gamma, ncol = ncol(terms$A))
  est <- terms$beta0[j] - as.numeric(gamma %*% terms$A[j, ])
  if (isTRUE(terms$numeric)) {
    return(list(estimate = est, se = sqrt(.iv_sensitivity_var_numeric(terms, gamma)[, j])))
  }
  quad <- terms$s00[j] -
    2 * as.numeric(gamma %*% terms$s01[j, ]) +
    rowSums((gamma %*% terms$S11[[j]]) * gamma)
  list(estimate = est, se = sqrt(pmax(0, terms$cfac[j] * quad)))
}

# Union bounds over the rows of gamma ------------------------------------------
.iv_sensitivity_bounds <- function(terms, gamma, level = 0.95) {
  zcrit <- stats::qnorm(1 - (1 - level) / 2)
  k <- length(terms$beta0)
  lo <- hi <- numeric(k)
  for (j in seq_len(k)) {
    ev <- .iv_sensitivity_eval(terms, j, gamma)
    lo[j] <- min(ev$estimate - zcrit * ev$se)
    hi[j] <- max(ev$estimate + zcrit * ev$se)
  }
  list(lo = lo, hi = hi)
}


# Points of a box [lo, hi] at which UCI bounds are evaluated: the vertices in
# closed form; a dense grid when the Conley covariance needs repair, because
# the bounds then need not sit at a vertex.
.uci_dense_steps <- function(p) {
  as.integer(min(101, max(2, floor(5000^(1 / p)))))
}

.uci_box_points <- function(terms, lo, hi = NULL) {
  if (is.null(hi)) {
    hi <- abs(as.numeric(lo))
    lo <- -hi
  }
  if (!isTRUE(terms$numeric)) {
    corners <- as.matrix(expand.grid(Map(function(a, b) unique(c(a, b)), lo, hi), KEEP.OUT.ATTRS = FALSE))
    return(unname(corners))
  }
  p <- length(lo)
  .make_gamma_grid(gmin = lo, gmax = hi, steps = rep(.uci_dense_steps(p), p))
}

# Exact tipping point per coefficient -----------------------------------------
# The smallest Delta at which the interval includes zero, where the direct-
# effect coefficient lies in Delta * [-g1, g1] (UCI) or has prior covariance
# Delta^2 * Omega1 (LTZ). Returns 0 when the baseline interval includes zero
# and Inf when the direct effect does not move the coefficient.
.exact_tipping_points <- function(terms, method, level = 0.95, g1 = NULL, Omega1 = NULL,
                                  coef_names = NULL) {
  zcrit <- stats::qnorm(1 - (1 - level) / 2)
  k <- length(terms$beta0)
  se0 <- sqrt(pmax(0, diag(as.matrix(terms$vcov0))))
  out <- numeric(k)

  for (j in seq_len(k)) {
    b <- terms$beta0[j]
    if (abs(b) - zcrit * se0[j] <= 0) {
      out[j] <- 0
      next
    }
    if (identical(method, "ltz")) {
      spread <- sum((terms$A[j, , drop = FALSE] %*% Omega1) * terms$A[j, , drop = FALSE])
      out[j] <- if (spread <= 0) Inf else sqrt((b / zcrit)^2 - se0[j]^2) / sqrt(spread)
      next
    }

    vertices <- .uci_box_points(terms, g1)
    gap <- function(delta) {
      ev <- .iv_sensitivity_eval(terms, j, delta * vertices)
      if (b > 0) min(ev$estimate - zcrit * ev$se) else -max(ev$estimate + zcrit * ev$se)
    }
    shift <- max(abs(vertices %*% terms$A[j, ]))
    if (!is.finite(shift) || shift <= 0) {
      out[j] <- Inf
      next
    }
    upper <- (abs(b) - zcrit * se0[j]) / shift
    tries <- 0L
    while (gap(upper) > 0 && tries < 60L) {
      upper <- upper * 2
      tries <- tries + 1L
    }
    out[j] <- if (gap(upper) > 0) Inf else
      stats::uniroot(gap, c(0, upper), tol = 1e-10 * upper)$root
  }

  stats::setNames(out, coef_names)
}

.make_gamma_grid <- function(gmin, gmax, steps) {
  p <- length(gmin)
  steps <- rep_len(steps, p)
  # At least the two ends of each range, so the corners of the box are always
  # evaluated
  grids <- lapply(seq_len(p), function(j) unique(seq(gmin[j], gmax[j], length.out = max(2L, steps[j]))))
  as.matrix(expand.grid(grids, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE))
}

.sp_uci_mats <- function(y, X, Z, inst_idx, gamma_grid,
                        level = 0.95,
                        vcov = c("hc1", "hc0", "iid", "cluster"),
                        cluster_id = NULL,
                        coef_names = colnames(X),
                        direct_effect = NULL,
                        direct_effect_names = NULL,
                        prepared_design = NULL,
                        df_fe = 0,
                        prepared_terms = NULL) {
  y <- as.numeric(y)
  X <- as.matrix(X)
  Z <- as.matrix(Z)

  G <- if (is.null(direct_effect)) {
    inst_idx <- as.integer(inst_idx)
    Z[, inst_idx, drop = FALSE]
  } else {
    as.matrix(direct_effect)
  }
  if (nrow(G) != nrow(Z)) {
    stop("`direct_effect` must have the same number of rows as `Z`.")
  }
  if (ncol(gamma_grid) != ncol(G)) {
    stop("`gamma_grid` must have one column per direct-effect regressor.")
  }
  if (is.null(direct_effect_names)) {
    direct_effect_names <- colnames(G)
  }

  # Every grid point is evaluated in closed form from one baseline fit; the
  # bounds equal those of refitting the adjusted outcome at each grid point.
  terms <- prepared_terms %||% .iv_sensitivity_terms(
    y = y, X = X, Z = Z, G = G,
    vcov = vcov,
    cluster_id = cluster_id,
    prepared_design = prepared_design,
    df_fe = df_fe
  )
  gamma_grid <- as.matrix(gamma_grid)
  if (isTRUE(terms$numeric)) {
    # Repaired Conley covariance: add a dense grid over the requested box, the
    # same points the exact tipping point and the surfaces use.
    gamma_grid <- rbind(gamma_grid, .uci_box_points(
      terms, apply(gamma_grid, 2, min), apply(gamma_grid, 2, max)
    ))
  }
  bounds <- .iv_sensitivity_bounds(terms, gamma_grid, level = level)

  out <- data.frame(
    term = coef_names,
    conf.low = bounds$lo,
    conf.high = bounds$hi,
    row.names = NULL
  )
  if (isTRUE(terms$numeric)) {
    attr(out, "notes") <- .conley_uci_note
  }
  out
}

.conley_psd_message <- paste(
  "The Conley covariance matrix is not positive semidefinite in this sample;",
  "its negative eigenvalues were set to zero. Standard errors, UCI bounds and",
  "LTZ intervals all use the repaired matrix. A Bartlett kernel or a different",
  "cutoff may avoid the repair."
)

.conley_uci_note <- paste(
  "UCI bounds were computed on a dense grid with the repaired Conley covariance",
  "because the Conley score covariance is not positive semidefinite."
)

#' Local-to-Zero Inference for Plausibly Exogenous IV
#'
#' Deprecated in spliv 0.3.0 and scheduled for removal in the next release. Use `spliv(method = "ltz", prior = ...)` instead.
#'
#' Formula-level wrapper over the matrix core LTZ implementation.
#'
#' @param formula IV formula `y ~ X | Z`.
#' @param data Data frame.
#' @param omega Prior covariance matrix over instrument direct effects.
#' @param mu Prior mean vector over instrument direct effects.
#' @param level Confidence level.
#' @param vcov One of `"iid"`, `"hc0"`, `"hc1"`, `"cluster"`.
#' @param cluster Cluster ids when `vcov = "cluster"`.
#'
#' @return Data frame with adjusted estimates and confidence intervals.
#' @examples
#' set.seed(3)
#' d <- data.frame(y = rnorm(80), x = rnorm(80), z = rnorm(80))
#' prior <- sp_prior_ltz(y ~ x | z, d, inst_vary = "z", sd = 0.1)
#' sp_ltz(y ~ x | z, d, prior$omega, prior$mu)
#' @export
sp_ltz <- function(formula, data, omega, mu,
                       level = 0.95,
                       vcov = c("hc1", "hc0", "iid", "cluster"),
                       cluster = NULL) {
  .spliv_deprecated("sp_ltz()", '`spliv(method = "ltz", prior = list(mu = ..., Omega = ...))`')
  vcov <- match.arg(tolower(vcov), c("hc1", "hc0", "iid", "cluster"))
  parsed <- .iv_parse(formula, data)
  cluster_id <- NULL
  if (vcov == "cluster") {
    if (is.null(cluster)) {
      stop("vcov='cluster' requires cluster.")
    }
    cluster_id <- as.vector(cluster)[parsed$keep]
  }

  out <- .sp_ltz_mats(
    y = parsed$y,
    X = parsed$X,
    Z = parsed$Z,
    mu = mu,
    Omega = omega,
    level = level,
    vcov = vcov,
    cluster_id = cluster_id,
    coef_names = parsed$coef_names,
    inst_names = parsed$inst_names
  )
  out$table
}

#' Union of Confidence Intervals for Plausibly Exogenous IV
#'
#' Deprecated in spliv 0.3.0 and scheduled for removal in the next release. Use `spliv(method = "uci", grid = ...)` instead.
#'
#' Formula-level wrapper over the matrix core UCI implementation.
#'
#' @param formula IV formula `y ~ X | Z`.
#' @param data Data frame.
#' @param inst Instrument names to vary.
#' @param gmin Lower bound(s) on gamma.
#' @param gmax Upper bound(s) on gamma.
#' @param grid Grid size per varied instrument.
#' @param level Confidence level.
#' @param vcov One of `"iid"`, `"hc0"`, `"hc1"`, `"cluster"`.
#' @param cluster Cluster ids when `vcov = "cluster"`.
#'
#' @return Data frame with union confidence intervals.
#' @examples
#' set.seed(4)
#' d <- data.frame(y = rnorm(80), x = rnorm(80), z = rnorm(80))
#' sp_uci(y ~ x | z, d, inst = "z", gmin = -0.1, gmax = 0.1, grid = 5)
#' @export
sp_uci <- function(formula, data,
                       inst,
                       gmin,
                       gmax,
                       grid = 21,
                       level = 0.95,
                       vcov = c("hc1", "hc0", "iid", "cluster"),
                       cluster = NULL) {
  .spliv_deprecated("sp_uci()", '`spliv(method = "uci", grid = list(inst = ..., gmin = ..., gmax = ...))`')
  vcov <- match.arg(tolower(vcov), c("hc1", "hc0", "iid", "cluster"))
  parsed <- .iv_parse(formula, data)
  if (missing(inst) || length(inst) < 1) {
    stop("Provide inst = c('z1','z2',...) instrument names to vary.")
  }
  if (!all(inst %in% parsed$inst_names)) {
    stop("Some inst names were not found in Z.")
  }
  inst_idx <- match(inst, parsed$inst_names)

  if (length(gmin) == 1) gmin <- rep(gmin, length(inst_idx))
  if (length(gmax) == 1) gmax <- rep(gmax, length(inst_idx))
  if (length(grid) == 1) grid <- rep(grid, length(inst_idx))

  gamma_grid <- .make_gamma_grid(gmin = gmin, gmax = gmax, steps = grid)
  cluster_id <- NULL
  if (vcov == "cluster") {
    if (is.null(cluster)) {
      stop("vcov='cluster' requires cluster.")
    }
    cluster_id <- as.vector(cluster)[parsed$keep]
  }

  .sp_uci_mats(
    y = parsed$y,
    X = parsed$X,
    Z = parsed$Z,
    inst_idx = inst_idx,
    gamma_grid = gamma_grid,
    level = level,
    vcov = vcov,
    cluster_id = cluster_id,
    coef_names = parsed$coef_names
  )
}
