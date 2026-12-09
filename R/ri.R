## ============================================================================
## Randomization inference by shuffling years of the instrument
##
## Under the sharp null H0(beta0, theta), the adjusted outcome
##   y*(beta0, theta) = y - beta0 x - theta D
## does not depend on the instrument's assignment, where D is the direct-effect
## regressor of the UCI model (z~ / sd for a uniform violation, d z~ / sd for a
## pattern). If whole years of the instrument are exchangeable, swapping years
## across all units at once draws from the instrument's null distribution while
## keeping each year's spatial pattern.
##
## The statistic is the studentized Anderson-Rubin statistic: the squared t of
## the instrument in a regression of y* on the instrument, fixed effects, and
## controls. Its numerator and variance are linear and quadratic in
## (1, -beta0, -theta), so each draw is reduced to a 3-vector of coefficients
## and a 3 x 3 score matrix, and p-values for any (beta0, theta) are cheap.
## The RI set under |theta| <= delta keeps beta0 when some theta in the box
## gives p > 1 - level.
## ============================================================================

#' Randomization Inference by Shuffling Years of the Instrument
#'
#' Tests the treatment effect by re-assigning whole years of the instrument
#' across all units: the instrument observed in year \eqn{t} is replaced by the
#' instrument the same unit received in year \eqn{\pi(t)}, for a random
#' permutation \eqn{\pi} of years. Each draw keeps the spatial pattern of every
#' year's shock, which suits weather and other shocks that are spatially
#' correlated but exchangeable across years.
#'
#' The statistic is the studentized Anderson-Rubin statistic for
#' \eqn{H_0: \beta = \beta_0}, computed with the covariance in `vcov`, which
#' keeps the test valid under weak instruments and, asymptotically, when only
#' the weak null holds. With `delta > 0` the test allows a direct effect of the
#' instrument bounded as in [spliv()] with `method = "uci"`: a value
#' \eqn{\beta_0} is rejected only if it is rejected for every direct effect in
#' the bound.
#'
#' @inheritParams spliv
#' @param unit,time Unit and period identifiers, as one-sided formulas or
#'   column names. Years are shuffled across all units at once.
#' @param draws Number of random permutations of years. If the number of
#'   distinct permutations is no larger than `draws`, all are used and the test
#'   is exact.
#' @param beta0 Null value reported as `p_value`. Default `0`.
#' @param delta Non-negative bound on the direct effect, in the units of
#'   [spliv()] (outcome units per residual SD of the instrument, or per unit of
#'   a `violation_pattern`). Default `0`, the exclusion restriction.
#' @param level Confidence level of the randomization-inference set.
#' @param beta_grid Values of \eqn{\beta_0} at which to invert the test.
#'   Defaults to 801 points spanning the 2SLS estimate plus or minus ten
#'   standard errors.
#' @param theta_points Number of direct-effect values checked in
#'   \eqn{[-\delta, \delta]} when `delta > 0`.
#' @param seed Optional seed for the permutations. The global random number
#'   state is restored afterwards.
#'
#' @details Observations whose unit has no instrument value in the shuffled
#'   year are dropped from that draw. When the instrument is a column of
#'   `data`, values from rows outside the estimation sample are used before
#'   dropping. The randomization-inference set is computed on `beta_grid`; an
#'   interval that reaches the edge of the grid is reported as open on that
#'   side.
#'
#' @return An object of class `spliv_ri` with the p-value at `beta0`, the
#'   randomization-inference set as a data frame of intervals, the p-value
#'   curve over `beta_grid`, and the draws' statistics at `beta0`.
#'
#' @examples
#' set.seed(1)
#' units <- 40; years <- 8
#' d <- expand.grid(id = seq_len(units), year = seq_len(years))
#' shock <- rnorm(years)
#' d$z <- shock[d$year] + rnorm(nrow(d), sd = 0.5)
#' d$x <- d$z + rnorm(nrow(d))
#' d$y <- 0.5 * d$x + rnorm(nrow(d))
#' ri <- spliv_ri(y ~ x | z, d, fe = ~ id, unit = ~ id, time = ~ year,
#'                draws = 199, seed = 2)
#' ri
#' @export
spliv_ri <- function(formula,
                     data,
                     unit,
                     time,
                     fe = NULL,
                     fe_engine = c("fixest", "lfe"),
                     vcov = c("hc1", "iid", "cluster"),
                     cluster = NULL,
                     draws = 999,
                     beta0 = 0,
                     delta = 0,
                     violation_pattern = NULL,
                     scale_instrument = c("residual_sd", "none"),
                     level = 0.95,
                     beta_grid = NULL,
                     theta_points = 21,
                     seed = NULL) {
  if (!is.numeric(draws) || length(draws) != 1L || draws < 19) {
    stop("`draws` must be a number of at least 19.")
  }
  if (!is.numeric(delta) || length(delta) != 1L || !is.finite(delta) || delta < 0) {
    stop("`delta` must be a non-negative finite number.")
  }
  if (!is.numeric(level) || length(level) != 1L || level <= 0 || level >= 1) {
    stop("`level` must be between 0 and 1.")
  }
  unit_name <- .conley_var_name(unit)
  time_name <- .conley_var_name(time)
  if (!all(c(unit_name, time_name) %in% names(data))) {
    stop("`unit` and `time` must name columns of `data`.")
  }

  # ---- Prepared design (residualized y, X, Z, W and the dependence) ---------
  vcov_arg <- if (inherits(vcov, "spliv_conley")) vcov else .normalize_vcov(vcov, c("hc1", "iid", "cluster"))$type
  prepared <- .spliv_impl(
    formula = formula, data = data, fe = fe, fe_engine = fe_engine,
    vcov = vcov_arg, cluster = cluster, method = "uci", delta = 0,
    violation_pattern = violation_pattern, scale_instrument = scale_instrument,
    .prepare_only = TRUE
  )
  ctx <- .ri_context(prepared, data, fe, unit_name, time_name, violation_pattern)

  # ---- Permutations of years -------------------------------------------------
  perms <- .with_seed(seed, .ri_permutations(length(ctx$years), draws))
  exact <- isTRUE(attr(perms, "exact"))

  # ---- Observed statistic pieces and draws -----------------------------------
  obs <- .ri_draw_pieces(ctx, seq_len(length(ctx$years)))
  pieces <- lapply(seq_len(nrow(perms)), function(b) .ri_draw_pieces(ctx, perms[b, ]))
  kept <- vapply(pieces, function(p) p$n / ctx$n, numeric(1))

  # ---- Inversion over beta0 and theta ----------------------------------------
  est <- obs$coef[1] / obs$coef[2]
  se_wald <- sqrt(.ri_quad(obs$M, c(1, -est, 0))) / abs(obs$coef[2])
  if (is.null(beta_grid)) {
    half <- 10 * if (is.finite(se_wald) && se_wald > 0) se_wald else max(1, abs(est))
    beta_grid <- seq(est - half, est + half, length.out = 801)
  }
  beta_grid <- sort(unique(c(as.numeric(beta_grid), beta0)))
  theta_grid <- if (delta > 0) {
    sort(unique(c(seq(-delta, delta, length.out = theta_points), 0)))
  } else {
    0
  }

  p_curve <- .ri_pvalues(obs, pieces, beta_grid, theta_grid, exact)
  alpha <- 1 - level
  set <- .ri_intervals(beta_grid, p_curve > alpha)
  p_at_null <- p_curve[match(beta0, beta_grid)]

  # Null statistics at beta0 and the least favorable theta, for plotting
  theta_star <- .ri_least_favorable_theta(obs, pieces, beta0, theta_grid, exact)
  v0 <- c(1, -beta0, -theta_star)
  null_stats <- vapply(pieces, function(p) .ri_stat(p, v0), numeric(1))

  structure(
    list(
      term = ctx$x_name,
      instrument = ctx$z_name,
      estimate = est,
      std.error = se_wald,
      beta0 = beta0,
      p_value = p_at_null,
      level = level,
      ri_set = set,
      beta_grid = beta_grid,
      p_curve = p_curve,
      delta = delta,
      theta_grid = theta_grid,
      observed_stat = .ri_stat(obs, v0),
      null_stats = null_stats,
      draws = nrow(perms),
      exact = exact,
      share_kept = kept,
      years = ctx$years,
      scheme = "shuffle years",
      vcov = prepared$vcov,
      n = ctx$n
    ),
    class = "spliv_ri"
  )
}

#' @export
print.spliv_ri <- function(x, ...) {
  fmt <- function(v) format(signif(v, 4))
  cat("spliv randomization inference (", x$scheme, ", ", x$draws,
      if (x$exact) " permutations, exact" else " draws", ")\n", sep = "")
  cat("  treatment:", x$term, "  instrument:", x$instrument, "  covariance:", x$vcov, "\n")
  cat("  2SLS estimate:", fmt(x$estimate), "\n")
  if (x$delta > 0) {
    cat("  direct effect allowed up to |theta| <=", fmt(x$delta), "\n")
  }
  cat("  p-value for beta =", fmt(x$beta0), ":", fmt(x$p_value), "\n")
  cat(" ", paste0(round(100 * x$level), "%"), "randomization-inference set:",
      .ri_format_set(x$ri_set), "\n")
  if (any(x$share_kept < 1)) {
    cat("  draws kept", paste0(fmt(100 * min(x$share_kept)), "-", fmt(100 * max(x$share_kept)), "%"),
        "of observations (shuffled years without instrument values are dropped)\n")
  }
  invisible(x)
}


## ---- Internals -------------------------------------------------------------

.with_seed <- function(seed, expr) {
  if (is.null(seed)) {
    return(expr)
  }
  had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (had_seed) {
    old <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
    on.exit(assign(".Random.seed", old, envir = globalenv()), add = TRUE)
  } else {
    on.exit(rm(".Random.seed", envir = globalenv()), add = TRUE)
  }
  set.seed(seed)
  force(expr)
}

# Everything the draws need, aligned to the estimation sample
.ri_context <- function(prepared, data, fe, unit_name, time_name, violation_pattern) {
  if (!is.null(prepared$bpe_joint)) {
    stop("`spliv_ri()` does not support BPE designs.")
  }
  X <- prepared$X
  Z <- prepared$Z
  x_name <- setdiff(colnames(X), colnames(Z))
  z_name <- setdiff(colnames(Z), colnames(X))
  if (length(x_name) != 1L || length(z_name) != 1L) {
    stop("`spliv_ri()` supports one endogenous treatment and one excluded instrument.")
  }
  parsed <- prepared$parsed
  data_cc <- prepared$data_cc
  n <- nrow(data_cc)

  # Raw outcome, treatment, instrument, and controls in the estimation sample
  y_raw <- parsed$y
  x_raw <- parsed$X[, x_name]
  z_raw <- parsed$Z[, z_name]
  w_names <- setdiff(colnames(parsed$X), x_name)
  W_raw <- parsed$X[, w_names, drop = FALSE]

  # Direct-effect regressor: the UCI design's G for the excluded instrument
  state <- prepared$violation_pattern_state
  D <- if (!is.null(state)) {
    as.numeric(state$direct_effect)
  } else {
    sd_z <- if (identical(prepared$scale_instrument, "none")) 1 else prepared$residualized_instrument_sd[[z_name]]
    as.numeric(Z[, z_name]) / sd_z
  }

  # Instrument lookup by (unit, period); use all rows of `data` when the
  # instrument is a column, so values outside the sample can be drawn.
  unit <- data_cc[[unit_name]]
  tvals <- data_cc[[time_name]]
  years <- sort(unique(tvals))
  t_idx <- match(tvals, years)
  if (anyDuplicated(paste(unit, t_idx))) {
    stop("Shuffling years needs at most one observation per unit and period.")
  }
  lookup_key <- paste(unit, t_idx)
  lookup_val <- as.numeric(z_raw)
  if (z_name %in% names(data)) {
    t_all <- match(data[[time_name]], years)
    ok <- !is.na(t_all) & !is.na(data[[z_name]]) & !is.na(data[[unit_name]])
    extra_key <- paste(data[[unit_name]][ok], t_all[ok])
    add <- !(extra_key %in% lookup_key)
    lookup_key <- c(lookup_key, extra_key[add])
    lookup_val <- c(lookup_val, as.numeric(data[[z_name]][ok][add]))
  }

  fe_frame <- if (!is.null(fe)) .build_fe_frame(fe, data_cc) else NULL
  list(
    n = n, x_name = x_name, z_name = z_name,
    V_raw = cbind(y = y_raw, x = x_raw, D = D),
    W_raw = W_raw,
    unit = unit, t_idx = t_idx, years = years,
    lookup_key = lookup_key, lookup_val = lookup_val,
    fe_frame = fe_frame,
    vcov = prepared$vcov,
    dep = prepared$cluster_id
  )
}

# Random (or all) permutations of the period index
.ri_permutations <- function(T_n, draws) {
  if (T_n < 2L) {
    stop("Shuffling years needs at least two periods.")
  }
  n_perm <- factorial(T_n)
  if (n_perm <= draws) {
    out <- .all_permutations(T_n)
    attr(out, "exact") <- TRUE
    return(out)
  }
  out <- t(replicate(draws, sample.int(T_n)))
  attr(out, "exact") <- FALSE
  out
}

.all_permutations <- function(m) {
  if (m == 1L) {
    return(matrix(1L, 1, 1))
  }
  sub <- .all_permutations(m - 1L)
  do.call(rbind, lapply(seq_len(m), function(i) cbind(i, matrix(setdiff(seq_len(m), i)[sub], nrow(sub)))))
}

# Residualize columns on the fixed effects and controls within `rows`
.ri_partial <- function(M, rows, ctx) {
  M <- as.matrix(M)[rows, , drop = FALSE]
  Wr <- ctx$W_raw[rows, , drop = FALSE]
  if (!is.null(ctx$fe_frame)) {
    both <- fixest::demean(cbind(M, Wr), f = ctx$fe_frame[rows, , drop = FALSE])
    M <- both[, seq_len(ncol(M)), drop = FALSE]
    Wr <- .drop_intercept_and_constants(both[, -seq_len(ncol(M)), drop = FALSE])
  }
  if (ncol(Wr)) {
    M <- qr.resid(qr(Wr), M)
  }
  list(M = M, k = 1L + ncol(Wr))
}

# Coefficients of (y, x, D) on the shuffled instrument and their score matrix
.ri_draw_pieces <- function(ctx, perm) {
  z_b <- ctx$lookup_val[match(paste(ctx$unit, perm[ctx$t_idx]), ctx$lookup_key)]
  rows <- which(!is.na(z_b))
  part <- .ri_partial(cbind(ctx$V_raw, z = z_b), rows, ctx)
  V <- part$M[, 1:3, drop = FALSE]
  zt <- part$M[, 4]
  szz <- sum(zt^2)
  coef <- as.numeric(crossprod(V, zt)) / szz
  E <- V - outer(zt, coef)
  n_b <- length(rows)

  if (identical(ctx$vcov, "iid")) {
    M <- crossprod(E) / max(1, n_b - part$k) / szz
  } else {
    S <- matrix(0, ctx$n, 3)
    S[rows, ] <- (zt / szz) * E
    dep <- ctx$dep
    if (identical(ctx$vcov, "cluster")) {
      dep_b <- droplevels(as.factor(dep)[rows])
      fac <- .dep_factor("cluster", n_b, part$k, dep_b)
      M <- fac * crossprod(rowsum(S[rows, , drop = FALSE], dep_b, reorder = FALSE))
    } else {
      M <- .dep_factor(ctx$vcov, n_b, part$k, dep) * .dep_cross(S, S, ctx$vcov, dep)
      if (identical(ctx$vcov, "conley")) {
        M <- .psd_fix(M)
      }
    }
  }
  list(coef = coef, M = M, n = n_b)
}

.ri_quad <- function(M, v) as.numeric(crossprod(v, M %*% v))

.ri_stat <- function(p, v) {
  num <- sum(p$coef * v)^2
  den <- .ri_quad(p$M, v)
  if (den <= 0) Inf else num / den
}

# Statistics for every (beta0, theta) for one draw, as a beta x theta matrix
.ri_stat_grid <- function(p, beta_grid, theta_grid) {
  c1 <- p$coef
  M <- p$M
  num <- outer(beta_grid, theta_grid, function(b, t) (c1[1] - b * c1[2] - t * c1[3])^2)
  den <- outer(beta_grid, theta_grid, function(b, t) {
    M[1, 1] + b^2 * M[2, 2] + t^2 * M[3, 3] -
      2 * b * M[1, 2] - 2 * t * M[1, 3] + 2 * b * t * M[2, 3]
  })
  out <- num / den
  out[den <= 0] <- Inf
  out
}

# p-value at each beta0, maximized over theta
.ri_pvalues <- function(obs, pieces, beta_grid, theta_grid, exact) {
  T0 <- .ri_stat_grid(obs, beta_grid, theta_grid)
  count <- matrix(0, length(beta_grid), length(theta_grid))
  tol <- 1e-10 * pmax(1, abs(T0))
  for (p in pieces) {
    count <- count + (.ri_stat_grid(p, beta_grid, theta_grid) >= T0 - tol)
  }
  B <- length(pieces)
  p <- if (exact) count / B else (1 + count) / (B + 1)
  apply(p, 1, max)
}

.ri_least_favorable_theta <- function(obs, pieces, beta0, theta_grid, exact) {
  if (length(theta_grid) == 1L) {
    return(theta_grid)
  }
  T0 <- .ri_stat_grid(obs, beta0, theta_grid)[1, ]
  count <- numeric(length(theta_grid))
  for (p in pieces) {
    count <- count + (.ri_stat_grid(p, beta0, theta_grid)[1, ] >= T0 - 1e-10 * pmax(1, abs(T0)))
  }
  theta_grid[which.max(count)]
}

# Contiguous runs of accepted grid points, flagged when they touch the edge
.ri_intervals <- function(grid, accept) {
  if (!any(accept)) {
    return(data.frame(lower = numeric(0), upper = numeric(0),
                      open_lower = logical(0), open_upper = logical(0)))
  }
  r <- rle(accept)
  ends <- cumsum(r$lengths)
  starts <- ends - r$lengths + 1L
  keep <- r$values
  data.frame(
    lower = grid[starts[keep]],
    upper = grid[ends[keep]],
    open_lower = starts[keep] == 1L,
    open_upper = ends[keep] == length(grid)
  )
}

.ri_format_set <- function(set) {
  if (!nrow(set)) {
    return("empty on the grid")
  }
  fmt <- function(v) format(signif(v, 4))
  paste(vapply(seq_len(nrow(set)), function(i) {
    lo <- if (set$open_lower[i]) paste0("(<= ", fmt(set$lower[i]), ")") else fmt(set$lower[i])
    hi <- if (set$open_upper[i]) paste0("(>= ", fmt(set$upper[i]), ")") else fmt(set$upper[i])
    paste0("[", lo, ", ", hi, "]")
  }, character(1)), collapse = " and ")
}
