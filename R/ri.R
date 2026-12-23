## ============================================================================
## Randomization inference by shuffling the instrument
##
## Under the sharp null H0(beta0, theta), the adjusted outcome
##   y*(beta0, theta) = y - beta0 x - theta D
## does not depend on the instrument's assignment, where D is the direct-effect
## regressor of the UCI model (z~ / sd for a uniform violation, d z~ / sd for a
## pattern). Two assignment schemes are supported:
##   years  every unit's instrument in period t is replaced by its own value in
##          period pi(t); whole periods move together, so each period's spatial
##          pattern is kept (weather and other common shocks);
##   units  every unit's instrument series is replaced by that of unit pi(i);
##          suited to instruments assigned to states, districts, or other
##          clusters.
## Either permutation can be restricted to strata (groups of periods or of
## units) when assignment is only exchangeable within them.
##
## The statistic is the studentized Anderson-Rubin statistic: the squared t of
## the instrument in a regression of y* on the instrument, fixed effects, and
## controls. Its numerator and variance are linear and quadratic in
## (1, -beta0, -theta), so each draw is reduced to a 3-vector of coefficients
## and a 3 x 3 score matrix, and p-values for any (beta0, theta) are cheap.
## The RI set under |theta| <= delta keeps beta0 when some theta in the box
## gives p > 1 - level.
## ============================================================================

#' Randomization Inference by Shuffling the Instrument
#'
#' Tests the treatment effect by re-assigning the instrument under one of two
#' schemes. With `scheme = "years"`, the instrument a unit received in period
#' \eqn{t} is replaced by the value the same unit received in period
#' \eqn{\pi(t)}, for a random permutation \eqn{\pi} of periods; whole periods
#' move together, which keeps each period's spatial pattern and suits weather
#' and other common shocks. With `scheme = "units"`, each unit's instrument
#' series is replaced by that of unit \eqn{\pi(i)}, which suits instruments
#' assigned to states, districts, or other clusters. `strata` restricts the
#' permutation to groups of periods or units within which assignment is
#' exchangeable, such as regions.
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
#' @param unit Identifier of the unit that receives the instrument (a cell,
#'   district, or state), as a one-sided formula or column name. Several rows
#'   may share a unit and period, for example survey respondents in a state,
#'   if the instrument is the same for all of them.
#' @param time Period identifier, as a one-sided formula or column name.
#'   Required for `scheme = "years"`; optional for `scheme = "units"`.
#' @param scheme `"years"` to shuffle periods across all units at once, or
#'   `"units"` to shuffle units' instrument series.
#' @param strata Optional one-sided formula or column name. The permutation
#'   only exchanges periods (or units) in the same stratum, so `strata` must
#'   be constant within each period (or unit).
#' @param draws Number of random permutations. If the number of distinct
#'   permutations is no larger than `draws`, all are used and the test is
#'   exact.
#' @param beta0 Null value reported as `p_value`. Default `0`.
#' @param delta Non-negative bound on the direct effect, in the units of
#'   [spliv()] (outcome units per residual SD of the instrument, or per unit of
#'   a `violation_pattern`). Default `0`, the exclusion restriction.
#' @param level Confidence level of the randomization-inference set.
#' @param beta_grid Values of \eqn{\beta_0} at which to invert the test.
#'   Defaults to 801 points spanning the 2SLS estimate plus or minus ten
#'   standard errors.
#' @param theta_points Number of direct-effect values checked in
#'   \eqn{[-\delta, \delta]} when `delta > 0`. The p-value is the largest
#'   over these values; because it need not be monotone in the direct effect,
#'   it is rechecked on a grid ten times finer at `beta0` and next to the edges
#'   of the set. It remains a grid maximum, so the reported p-value can be
#'   slightly below the supremum over the interval.
#' @param seed Optional seed for the permutations. The global random number
#'   state is restored afterwards.
#'
#' @details Rows whose unit has no instrument value in the period it is
#'   assigned are dropped from that draw. When the instrument is a column of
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
#' spliv_ri(y ~ x | z, d, fe = ~ id, unit = ~ id, time = ~ year,
#'          draws = 199, seed = 2)
#'
#' # An instrument assigned to states, shuffled across states within regions
#' st <- data.frame(state = 1:30, region = rep(1:5, each = 6), z = rnorm(30))
#' p <- st[rep(1:30, each = 20), ]
#' p$x <- p$z + rnorm(nrow(p))
#' p$y <- 0.5 * p$x + rnorm(nrow(p))
#' spliv_ri(y ~ x + factor(region) | z + factor(region), p, unit = ~ state,
#'          scheme = "units", strata = ~ region, vcov = "cluster",
#'          cluster = ~ state, draws = 199, seed = 3)
#' @export
spliv_ri <- function(formula,
                     data,
                     unit,
                     time = NULL,
                     scheme = c("years", "units"),
                     strata = NULL,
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
  scheme <- match.arg(scheme)
  if (!is.numeric(draws) || length(draws) != 1L || !is.finite(draws) || draws < 19 || draws != round(draws)) {
    stop("`draws` must be a whole number of at least 19.")
  }
  if (!is.numeric(delta) || length(delta) != 1L || !is.finite(delta) || delta < 0) {
    stop("`delta` must be a non-negative finite number.")
  }
  if (!is.numeric(level) || length(level) != 1L || level <= 0 || level >= 1) {
    stop("`level` must be between 0 and 1.")
  }
  if (!is.numeric(theta_points) || length(theta_points) != 1L || !is.finite(theta_points) ||
      theta_points < 2 || theta_points != round(theta_points)) {
    stop("`theta_points` must be a whole number of at least 2.")
  }
  unit_name <- .conley_var_name(unit)
  time_name <- .conley_var_name(time)
  strata_name <- .conley_var_name(strata)
  if (identical(scheme, "years") && is.null(time_name)) {
    stop("`scheme = \"years\"` needs `time`.")
  }
  missing_vars <- setdiff(c(unit_name, time_name, strata_name), names(data))
  if (length(missing_vars)) {
    stop("Not found in `data`: ", paste(missing_vars, collapse = ", "))
  }

  # ---- Prepared design (residualized y, X, Z, W and the dependence) ---------
  vcov_arg <- if (inherits(vcov, "spliv_conley")) vcov else .normalize_vcov(vcov, c("hc1", "iid", "cluster"))$type
  prepared <- .spliv_impl(
    formula = formula, data = data, fe = fe, fe_engine = fe_engine,
    vcov = vcov_arg, cluster = cluster, method = "uci", delta = 0,
    violation_pattern = violation_pattern, scale_instrument = scale_instrument,
    .prepare_only = TRUE, .check_first_stage = FALSE
  )
  ctx <- .ri_context(prepared, data, fe, unit_name, time_name, strata_name, scheme)

  # ---- Permutations within strata ---------------------------------------------
  perms <- .with_seed(seed, .ri_permutations(ctx$perm_strata, draws))
  exact <- isTRUE(attr(perms, "exact"))

  # ---- Observed statistic pieces and draws -----------------------------------
  obs <- .ri_draw_pieces(ctx, seq_along(ctx$perm_strata))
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
  if (delta > 0) {
    # The p-value need not be monotone in theta, so the coarse grid can miss its
    # maximum. Recheck beta0 and the betas next to the edges of the set on a
    # grid ten times finer.
    fine <- seq(-delta, delta, length.out = 10L * (length(theta_grid) - 1L) + 1L)
    acc <- p_curve > alpha
    nb <- length(acc)
    edge <- which(acc != c(acc[-1L], acc[nb]) | acc != c(acc[1L], acc[-nb]))
    idx <- unique(c(match(beta0, beta_grid),
                    unlist(lapply(edge, function(i) max(1L, i - 2L):min(nb, i + 2L)))))
    p_curve[idx] <- pmax(p_curve[idx], .ri_pvalues(obs, pieces, beta_grid[idx], fine, exact))
    theta_grid <- sort(unique(c(theta_grid, fine)))
  }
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
      scheme = scheme,
      shuffled = ctx$perm_labels,
      strata = strata_name,
      n_strata = length(unique(ctx$perm_strata)),
      vcov = prepared$vcov,
      n = ctx$n
    ),
    class = "spliv_ri"
  )
}

#' @export
print.spliv_ri <- function(x, ...) {
  fmt <- function(v) format(signif(v, 4))
  what <- if (identical(x$scheme, "years")) "shuffle periods" else "shuffle units"
  within <- if (!is.null(x$strata)) paste0(" within ", x$n_strata, " strata of ", x$strata) else ""
  cat("spliv randomization inference (", what, within, ", ", x$draws,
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
        "of observations (rows without an instrument value in their assigned period are dropped)\n")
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

# Everything the draws need, aligned to the estimation sample ------------------
.ri_context <- function(prepared, data, fe, unit_name, time_name, strata_name, scheme) {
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
  z_raw <- as.numeric(parsed$Z[, z_name])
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

  # Units and periods as integer codes; a cross section is one period
  units <- unique(data_cc[[unit_name]])
  u_idx <- match(data_cc[[unit_name]], units)
  periods <- if (is.null(time_name)) 1L else sort(unique(data_cc[[time_name]]))
  t_idx <- if (is.null(time_name)) rep(1L, n) else match(data_cc[[time_name]], periods)
  if (anyNA(u_idx) || anyNA(t_idx)) {
    stop("`unit` and `time` cannot be missing in the estimation sample.")
  }
  U <- length(units)
  Tn <- length(periods)

  # Instrument by (unit, period) cell; it must be constant within a cell
  cell <- (u_idx - 1L) * Tn + t_idx
  lookup <- rep(NA_real_, U * Tn)
  lookup[cell] <- z_raw
  if (any(abs(lookup[cell] - z_raw) > 1e-10 * pmax(1, abs(z_raw)))) {
    stop("The instrument varies within some unit-period cells; shuffling needs one value per cell.")
  }
  # Cells outside the sample, from all rows of `data` when the instrument is a column
  if (z_name %in% names(data)) {
    u_all <- match(data[[unit_name]], units)
    t_all <- if (is.null(time_name)) rep(1L, nrow(data)) else match(data[[time_name]], periods)
    ok <- !is.na(u_all) & !is.na(t_all) & !is.na(data[[z_name]])
    extra <- (u_all[ok] - 1L) * Tn + t_all[ok]
    fill <- is.na(lookup[extra])
    lookup[extra[fill]] <- as.numeric(data[[z_name]][ok][fill])
  }

  # What gets permuted, and its strata
  perm_codes <- if (identical(scheme, "years")) t_idx else u_idx
  perm_labels <- if (identical(scheme, "years")) periods else units
  perm_strata <- rep(1L, length(perm_labels))
  if (!is.null(strata_name)) {
    s_val <- data_cc[[strata_name]]
    if (anyNA(s_val)) {
      stop("`strata` cannot be missing in the estimation sample.")
    }
    s_code <- match(s_val, unique(s_val))
    by_entity <- tapply(s_code, perm_codes, function(v) length(unique(v)))
    if (any(by_entity > 1L)) {
      stop("`strata` must be constant within each ",
           if (identical(scheme, "years")) "period" else "unit", ".")
    }
    perm_strata[perm_codes] <- s_code
  }

  ctx <- list(
    n = n, x_name = x_name, z_name = z_name, scheme = scheme,
    V_raw = cbind(y = y_raw, x = x_raw, D = D),
    W_raw = W_raw,
    u_idx = u_idx, t_idx = t_idx, Tn = Tn,
    lookup = lookup,
    perm_labels = perm_labels, perm_strata = perm_strata,
    fe_frame = if (!is.null(fe)) .build_fe_frame(fe, data_cc) else NULL,
    vcov = prepared$vcov,
    dep = prepared$cluster_id,
    df_fe = prepared$df_fe %||% 0
  )
  ctx$full <- .ri_full_sample_cache(ctx)
  ctx
}

# Permutations of entities (periods or units) within strata --------------------
.ri_permutations <- function(strata, draws) {
  m <- length(strata)
  groups <- split(seq_len(m), strata)
  if (all(lengths(groups) < 2L)) {
    stop("Nothing to shuffle: every stratum has a single ",
         "period or unit.")
  }
  n_perm <- prod(factorial(lengths(groups)))
  if (n_perm <= draws) {
    # Every combination of within-stratum permutations
    per_group <- lapply(groups, function(g) {
      p <- .all_permutations(length(g))
      matrix(g[p], nrow(p))
    })
    idx <- expand.grid(lapply(per_group, function(p) seq_len(nrow(p))))
    out <- matrix(seq_len(m), nrow(idx), m, byrow = TRUE)
    for (k in seq_along(groups)) {
      out[, groups[[k]]] <- per_group[[k]][idx[[k]], , drop = FALSE]
    }
    attr(out, "exact") <- TRUE
    return(out)
  }
  out <- matrix(seq_len(m), draws, m, byrow = TRUE)
  for (b in seq_len(draws)) {
    for (g in groups) {
      if (length(g) > 1L) out[b, g] <- g[sample.int(length(g))]
    }
  }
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

# Residualizing on fixed effects and controls ------------------------------------
# The full sample is residualized once; draws that drop rows redo it.
.ri_full_sample_cache <- function(ctx) {
  rows <- seq_len(ctx$n)
  Wr <- ctx$W_raw
  V <- ctx$V_raw
  if (!is.null(ctx$fe_frame)) {
    both <- fixest::demean(cbind(V, Wr), f = ctx$fe_frame)
    V <- both[, 1:3, drop = FALSE]
    Wr <- .drop_intercept_and_constants(both[, -(1:3), drop = FALSE])
  }
  qrW <- if (ncol(Wr)) qr(Wr) else NULL
  if (!is.null(qrW)) {
    V <- qr.resid(qrW, V)
  }
  list(V = V, qrW = qrW, k = 1L + ncol(Wr) + ctx$df_fe)
}

.ri_partial_z <- function(z, ctx) {
  if (!is.null(ctx$fe_frame)) {
    z <- fixest::demean(matrix(z), f = ctx$fe_frame)[, 1]
  }
  if (!is.null(ctx$full$qrW)) {
    z <- qr.resid(ctx$full$qrW, z)
  }
  as.numeric(z)
}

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
  # Fixed effects present among the kept rows
  df_fe <- if (is.null(ctx$fe_frame)) 0 else
    .fe_df_count(ctx$fe_frame, vcov = ctx$vcov,
                 cluster_id = if (identical(ctx$vcov, "cluster")) ctx$dep else NULL, rows = rows)
  list(M = M, k = 1L + ncol(Wr) + df_fe)
}

# Coefficients of (y, x, D) on the shuffled instrument and their score matrix --
.ri_draw_pieces <- function(ctx, perm) {
  cell <- if (identical(ctx$scheme, "years")) {
    (ctx$u_idx - 1L) * ctx$Tn + perm[ctx$t_idx]
  } else {
    (perm[ctx$u_idx] - 1L) * ctx$Tn + ctx$t_idx
  }
  z_b <- ctx$lookup[cell]
  rows <- which(!is.na(z_b))
  if (length(rows) == ctx$n) {
    V <- ctx$full$V
    zt <- .ri_partial_z(z_b, ctx)
    k <- ctx$full$k
  } else {
    part <- .ri_partial(cbind(ctx$V_raw, z = z_b), rows, ctx)
    V <- part$M[, 1:3, drop = FALSE]
    zt <- part$M[, 4]
    k <- part$k
  }
  szz <- sum(zt^2)
  coef <- as.numeric(crossprod(V, zt)) / szz
  E <- V - outer(zt, coef)
  n_b <- length(rows)

  if (identical(ctx$vcov, "iid")) {
    M <- crossprod(E) / max(1, n_b - k) / szz
  } else {
    S <- matrix(0, ctx$n, 3)
    S[rows, ] <- (zt / szz) * E
    dep <- ctx$dep
    if (identical(ctx$vcov, "cluster")) {
      dep_b <- droplevels(as.factor(dep)[rows])
      fac <- .dep_factor("cluster", n_b, k, dep_b)
      M <- fac * crossprod(rowsum(S[rows, , drop = FALSE], dep_b, reorder = FALSE))
    } else {
      M <- .dep_factor(ctx$vcov, n_b, k, dep) * .dep_cross(S, S, ctx$vcov, dep)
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
