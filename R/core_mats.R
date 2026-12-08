.safe_solve <- function(A, B = NULL) {
  if (is.null(B)) {
    return(qr.solve(A, diag(nrow(A))))
  }
  qr.solve(A, B)
}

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
  keep[is.na(vars) | vars < tol] <- FALSE
  if (!any(keep)) {
    return(matrix(0, nrow = nrow(M), ncol = 0))
  }
  M[, keep, drop = FALSE]
}

.prepare_iv_2sls_design <- function(X, Z,
                                    vcov = c("hc1", "hc0", "iid", "cluster"),
                                    cluster_id = NULL) {
  vcov <- match.arg(tolower(vcov), c("hc1", "hc0", "iid", "cluster"))
  X <- as.matrix(X)
  Z <- as.matrix(Z)

  n <- nrow(X)
  k <- ncol(X)
  ZZinv <- .safe_solve(crossprod(Z))
  XZ <- crossprod(X, Z)
  XPZX <- XZ %*% ZZinv %*% t(XZ)
  bread <- .safe_solve(XPZX)
  # beta = H Z'y; the clustered and robust variances are H meat_Z H'.
  H <- bread %*% XZ %*% ZZinv

  cluster_factor <- NULL
  cluster_count <- NULL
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
                          vcov = c("hc1", "hc0", "iid", "cluster"),
                          cluster_id = NULL,
                          prepared_design = NULL) {
  vcov <- match.arg(tolower(vcov), c("hc1", "hc0", "iid", "cluster"))

  y <- as.numeric(y)
  if (is.null(prepared_design)) {
    prepared_design <- .prepare_iv_2sls_design(
      X = X,
      Z = Z,
      vcov = vcov,
      cluster_id = cluster_id
    )
  } else if (!inherits(prepared_design, "spliv_prepared_iv_design")) {
    stop("`prepared_design` must be an internal prepared IV design.")
  }

  X <- prepared_design$X
  Z <- prepared_design$Z
  n <- prepared_design$n
  k <- prepared_design$k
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

  if (vcov %in% c("hc0", "hc1")) {
    Zu <- Z * u
    meat_Z <- crossprod(Zu)
    if (vcov == "hc1") {
      meat_Z <- (n / max(1, n - k)) * meat_Z
    }
    middle <- XZ %*% ZZinv %*% meat_Z %*% ZZinv %*% t(XZ)
    V <- bread %*% middle %*% bread
    return(list(beta = beta, vcov = V, resid = u, XZ = XZ, ZZinv = ZZinv, XPZX = XPZX))
  }

  cluster_id <- prepared_design$cluster_id
  G <- prepared_design$cluster_count

  # Cluster score sums Z_g'u_g in one pass, one row per cluster.
  scores <- rowsum(Z * u, cluster_id, reorder = FALSE)
  meat_Z <- crossprod(scores)

  meat_Z <- (G / (G - 1)) * ((n - 1) / max(1, n - k)) * meat_Z
  middle <- XZ %*% ZZinv %*% meat_Z %*% ZZinv %*% t(XZ)
  V <- bread %*% middle %*% bread
  list(beta = beta, vcov = V, resid = u, XZ = XZ, ZZinv = ZZinv, XPZX = XPZX)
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
                        prepared_A = NULL) {
  fit <- if (is.null(prepared_fit)) {
    .iv_2sls_mats(
      y, X, Z,
      vcov = vcov,
      cluster_id = cluster_id,
      prepared_design = prepared_design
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
                                  vcov = c("hc1", "hc0", "iid", "cluster"),
                                  cluster_id = NULL,
                                  prepared_design = NULL) {
  vcov <- match.arg(tolower(vcov), c("hc1", "hc0", "iid", "cluster"))
  if (is.null(prepared_design)) {
    prepared_design <- .prepare_iv_2sls_design(X = X, Z = Z, vcov = vcov, cluster_id = cluster_id)
  }
  fit0 <- .iv_2sls_mats(y, X, Z, vcov = vcov, cluster_id = cluster_id,
                        prepared_design = prepared_design)

  X <- prepared_design$X
  Z <- prepared_design$Z
  n <- prepared_design$n
  k <- prepared_design$k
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
    cfac <- diag(prepared_design$bread) / max(1, n - k)
  } else {
    P <- Z %*% t(H)
    cfac_scalar <- switch(
      vcov,
      hc0 = 1,
      hc1 = n / max(1, n - k),
      cluster = {
        G_cl <- prepared_design$cluster_count
        (G_cl / (G_cl - 1)) * ((n - 1) / max(1, n - k))
      }
    )
    for (j in seq_len(k)) {
      s_j <- P[, j] * u0
      T_j <- P[, j] * E
      if (identical(vcov, "cluster")) {
        s_j <- rowsum(s_j, prepared_design$cluster_id, reorder = FALSE)
        T_j <- rowsum(T_j, prepared_design$cluster_id, reorder = FALSE)
      }
      s_j <- as.numeric(s_j)
      T_j <- as.matrix(T_j)
      s00[j] <- sum(s_j^2)
      s01[j, ] <- as.numeric(crossprod(T_j, s_j))
      S11[[j]] <- crossprod(T_j)
    }
    cfac <- rep(cfac_scalar, k)
  }

  list(beta0 = as.numeric(fit0$beta), vcov0 = fit0$vcov, A = A,
       cfac = as.numeric(cfac), s00 = s00, s01 = s01, S11 = S11)
}

# Estimate and standard error of coefficient j at each row of gamma -----------
.iv_sensitivity_eval <- function(terms, j, gamma) {
  gamma <- matrix(gamma, ncol = ncol(terms$A))
  est <- terms$beta0[j] - as.numeric(gamma %*% terms$A[j, ])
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

.box_vertices <- function(half_width) {
  half_width <- abs(as.numeric(half_width))
  signs <- as.matrix(expand.grid(rep(list(c(-1, 1)), length(half_width)), KEEP.OUT.ATTRS = FALSE))
  sweep(signs, 2, half_width, `*`)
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

    vertices <- .box_vertices(g1)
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
  grids <- lapply(seq_len(p), function(j) seq(gmin[j], gmax[j], length.out = steps[j]))
  as.matrix(expand.grid(grids, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE))
}

.sp_uci_mats <- function(y, X, Z, inst_idx, gamma_grid,
                        level = 0.95,
                        vcov = c("hc1", "hc0", "iid", "cluster"),
                        cluster_id = NULL,
                        coef_names = colnames(X),
                        direct_effect = NULL,
                        direct_effect_names = NULL,
                        prepared_design = NULL) {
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
  terms <- .iv_sensitivity_terms(
    y = y, X = X, Z = Z, G = G,
    vcov = vcov,
    cluster_id = cluster_id,
    prepared_design = prepared_design
  )
  bounds <- .iv_sensitivity_bounds(terms, as.matrix(gamma_grid), level = level)

  data.frame(
    term = coef_names,
    conf.low = bounds$lo,
    conf.high = bounds$hi,
    row.names = NULL
  )
}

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
