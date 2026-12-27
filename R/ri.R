#' Randomization inference that shuffles the instrument
#'
#' Tests a value of the treatment effect by reassigning the instrument across
#' periods or across units and comparing the Anderson-Rubin statistic with its
#' distribution under these reassignments. The test does not need a strong first
#' stage or a large number of clusters.
#'
#' With `scheme = "years"`, all units receive their own instrument from another
#' period, and whole periods move together. This keeps the spatial pattern of
#' each period and suits weather and other shocks that many places share. With
#' `scheme = "units"`, each unit receives the instrument series of another unit.
#' If there are no more than `draws` possible reassignments, all of them are used.
#'
#' With `delta > 0`, the p-value is the largest one across all direct effects
#' between `-delta` and `delta`.
#'
#' @inheritParams spliv
#' @param unit,time The unit and period, as column names or one-sided formulas.
#'   `time` can be left out for a cross section with `scheme = "units"`.
#' @param scheme Shuffle `"years"` or `"units"`?
#' @param strata Optional. Shuffle only within the groups of this variable, as a
#'   column name or one-sided formula.
#' @param draws Number of random reassignments.
#' @param beta0 The effect to test.
#' @param delta The size of the direct effect; see [spliv()].
#' @param seed Optional seed for the random number generator.
#'
#' @return An object of class `spliv_ri`, a list that includes the 2SLS
#'   `estimate`, the `p_value` for `beta0`, and `ri_set`, the values of the
#'   treatment effect that the test does not reject. An infinite end means that
#'   the set continues beyond 10 standard errors from the estimate.
#' @export
#' @examples
#' set.seed(1)
#' d <- expand.grid(unit = 1:30, year = 1:10)
#' d$z <- rnorm(10)[d$year] + rnorm(300)
#' d$x <- d$z + rnorm(300)
#' d$y <- d$x + rnorm(300)
#' spliv_ri(y ~ x | z, d, unit = ~ unit, time = ~ year, fe = ~ unit, draws = 199, seed = 1)
spliv_ri <- function(formula, data, unit, time = NULL, scheme = c("years", "units"), strata = NULL,
                     fe = NULL, vcov = "hc1", cluster = NULL, draws = 999, beta0 = 0, delta = 0,
                     violation_pattern = NULL, scale_instrument = c("residual_sd", "none"),
                     level = 0.95, seed = NULL) {
  scheme <- match.arg(scheme)
  scale_instrument <- match.arg(scale_instrument)
  check_level(level)
  unit <- column_name(unit)
  time <- column_name(time)
  strata <- column_name(strata)
  if (scheme == "years" && is.null(time)) {
    stop("`scheme = \"years\"` needs `time`.")
  }
  if (!all(c(unit, time, strata) %in% names(data)) || anyNA(data[c(unit, time, strata)])) {
    stop("`unit`, `time` and `strata` must be columns of `data` without missing values.")
  }
  if (!is.numeric(delta) || length(delta) != 1L || !(delta >= 0)) {
    stop("`delta` must be a non-negative number.")
  }

  design <- iv_design(formula, data, fe, vcov, cluster)
  if (ncol(design$X) != 1L || ncol(design$Z) != 1L) {
    stop("Randomization inference needs one treatment and one excluded instrument.")
  }
  effect <- direct_effect(design, violation_pattern, data, "uci", scale_instrument)

  # The instrument in every unit (rows) and period (columns)
  sample <- design$data
  u <- match(sample[[unit]], unique(sample[[unit]]))
  t <- if (is.null(time)) rep(1L, design$n) else match(sample[[time]], sort(unique(sample[[time]])))
  z <- design$raw$Z[, 1]
  assigned <- matrix(NA_real_, max(u), max(t))
  assigned[cbind(u, t)] <- z
  if (any(abs(assigned[cbind(u, t)] - z) > 1e-10 * (1 + abs(z)))) {
    stop("The instrument must have one value per unit and period.")
  }
  shuffled <- if (scheme == "years") t else u
  group <- if (is.null(strata)) rep(1L, design$n) else sample[[strata]]
  if (anyDuplicated(unique(data.frame(shuffled, group))$shuffled)) {
    stop("`strata` must be constant within each period or unit that is shuffled.")
  }
  orders <- permutations(group[match(seq_len(max(shuffled)), shuffled)], draws, seed)

  observed <- ri_statistic(z, design, effect$G)
  shuffles <- lapply(seq_len(nrow(orders)), function(b) {
    cells <- if (scheme == "years") cbind(u, orders[b, t]) else cbind(orders[b, u], t)
    ri_statistic(assigned[cells], design, effect$G)
  })

  estimate <- design$beta[[1L]]
  se <- sqrt(sensitivity_terms(design, effect$G)[[1L]]$Q[1, 1])
  beta <- sort(unique(c(beta0, seq(estimate - 10 * se, estimate + 10 * se, length.out = 801))))
  theta <- if (delta > 0) seq(-delta, delta, length.out = 101) else 0
  p <- ri_p_values(observed, shuffles, beta, theta, exact = attr(orders, "exact"))
  structure(
    list(treatment = colnames(design$X), estimate = estimate, beta0 = beta0, p_value = p[beta == beta0],
         ri_set = accepted_ranges(beta, p > 1 - level), p_curve = data.frame(beta = beta, p_value = p),
         delta = delta, level = level, scheme = scheme, draws = nrow(orders), exact = attr(orders, "exact")),
    class = "spliv_ri"
  )
}

#' @export
print.spliv_ri <- function(x, digits = 4, ...) {
  cat("Randomization inference, shuffling ", x$scheme, " (", x$draws,
      if (x$exact) " reassignments, all possible)" else " draws)", "\n", sep = "")
  cat("  2SLS estimate for ", x$treatment, ": ", signif(x$estimate, digits), "\n", sep = "")
  if (x$delta > 0) {
    cat("  Direct effect up to ", signif(x$delta, digits), "\n", sep = "")
  }
  cat("  p-value for an effect of ", x$beta0, ": ", signif(x$p_value, digits), "\n", sep = "")
  cat("  ", 100 * x$level, "% set: ",
      paste0("[", signif(x$ri_set$lower, digits), ", ", signif(x$ri_set$upper, digits), "]", collapse = " and "), "\n", sep = "")
  invisible(x)
}

# Reassignments within groups, one per row: all of them if there are few, or
# random draws
permutations <- function(group, draws, seed) {
  members <- split(seq_along(group), group)
  if (all(lengths(members) == 1L)) {
    stop("Nothing to shuffle: every group has a single member.")
  }
  if (prod(factorial(lengths(members))) <= draws) {
    each <- lapply(members, all_orders)
    pick <- expand.grid(lapply(each, function(o) seq_len(nrow(o))))
    out <- matrix(0L, nrow(pick), length(group))
    for (g in seq_along(members)) {
      out[, members[[g]]] <- each[[g]][pick[[g]], ]
    }
    return(structure(out, exact = TRUE))
  }
  if (!is.null(seed)) {
    old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
    on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else assign(".Random.seed", old, globalenv()))
    set.seed(seed)
  }
  out <- matrix(seq_along(group), draws, length(group), byrow = TRUE)
  for (b in seq_len(draws)) {
    for (m in members) {
      out[b, m] <- m[sample.int(length(m))]
    }
  }
  structure(out, exact = FALSE)
}

all_orders <- function(v) {
  if (length(v) < 2L) {
    return(matrix(v, 1L))
  }
  do.call(rbind, lapply(seq_along(v), function(i) cbind(v[i], all_orders(v[-i]))))
}

# Coefficients of the outcome, treatment and direct-effect regressor on an
# assignment of the instrument, and the variance matrix of these coefficients.
# Rows without an instrument in their assigned cell are left out.
ri_statistic <- function(z, design, G) {
  rows <- which(!is.na(z))
  nuisance <- design$nuisance
  M <- cbind(design$raw$y, design$raw$X, G)
  if (length(rows) < design$n) {
    nuisance <- nuisance_terms(design$raw$W[rows, , drop = FALSE], nuisance$fe_ids[rows, , drop = FALSE])
  }
  M <- net_of(cbind(M, z)[rows, ], nuisance)
  z <- M[, 4]
  b <- drop(crossprod(M[, 1:3], z)) / sum(z^2)
  E <- M[, 1:3] - outer(z, b)
  scores <- matrix(0, design$n, 3)
  scores[rows, ] <- z * E / sum(z^2)
  V <- if (design$errors$type == "iid") crossprod(E) / sum(z^2) else meat(scores, design$errors)
  list(b = b, V = V * small_sample(design$errors, length(rows), 1 + ncol(nuisance$W) + design$n_fe))
}

# Anderson-Rubin statistic for every treatment effect (rows) and direct effect
# (columns)
ri_grid <- function(s, beta, theta) {
  v <- cbind(1, -rep(beta, length(theta)), -rep(theta, each = length(beta)))
  drop(v %*% s$b)^2 / pmax(rowSums((v %*% s$V) * v), 0)
}

ri_p_values <- function(observed, shuffles, beta, theta, exact) {
  target <- ri_grid(observed, beta, theta) * (1 - 1e-10)
  larger <- numeric(length(target))
  for (s in shuffles) {
    larger <- larger + (ri_grid(s, beta, theta) >= target)
  }
  p <- if (exact) larger / length(shuffles) else (larger + 1) / (length(shuffles) + 1)
  apply(matrix(p, length(beta)), 1, max)
}

# Ranges of accepted values; open-ended if they reach the edge of the grid
accepted_ranges <- function(beta, accepted) {
  runs <- rle(accepted)
  end <- cumsum(runs$lengths)
  start <- end - runs$lengths + 1L
  lower <- beta[start[runs$values]]
  upper <- beta[end[runs$values]]
  lower[lower == beta[1]] <- -Inf
  upper[upper == beta[length(beta)]] <- Inf
  data.frame(lower = lower, upper = upper)
}
