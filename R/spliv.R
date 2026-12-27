#' Instrumental-variables estimates when the instrument may affect the outcome directly
#'
#' Estimates a 2SLS model and shows how the result changes when the instrument
#' is allowed to have a direct effect on the outcome. The direct effect can be
#' the same everywhere, or follow a pattern across places and periods.
#'
#' Four methods are available. The union of confidence intervals (`"uci"`)
#' reports the widest interval across all direct effects between `-delta` and
#' `delta`. Local-to-zero inference (`"ltz"`) gives the direct effect a normal
#' prior with mean zero and standard deviation `delta`, or the prior in `prior`
#' (both from Conley, Hansen, and Rossi 2012). `"ar"` allows for the same direct
#' effects as `"uci"`, but is based on the test of Anderson and Rubin (1949),
#' which does not need a strong first stage. `"bpe"` estimates the direct effect
#' from a subset of the data; see [bpe_design()].
#'
#' `delta` is the direct effect of a one-standard-deviation change in the
#' instrument, net of controls and fixed effects, in units of the outcome. With
#' `delta = 0`, the results are those of 2SLS.
#'
#' Several instruments each get their own direct effect. Patterns need a model
#' with one treatment, and `"ar"` one with a single treatment and instrument.
#'
#' @param formula `y ~ x + w | z + w`, where `x` is the treatment, `z` the
#'   instrument, and `w` the controls, which belong on both sides.
#' @param data A data frame.
#' @param fe Fixed effects, as a one-sided formula such as `~ unit + year`.
#'   `a^b` is the interaction of `a` and `b`.
#' @param vcov Standard errors: `"iid"`, `"hc1"`, `"cluster"`, or the result of
#'   [spliv_conley()].
#' @param cluster For `vcov = "cluster"`, a one-sided formula such as `~ unit`
#'   or a vector with one value per row.
#' @param method `"uci"`, `"ltz"`, `"ar"`, or `"bpe"`.
#' @param delta The size of the direct effect: one number, or one per
#'   instrument. For `"uci"` and `"ar"`, a matrix with one row per instrument and columns
#'   for the lower and upper bound allows a range that is not symmetric.
#' @param prior For `"ltz"`, a list with the prior mean `mu` and variance
#'   `Omega` of the direct effects, instead of `delta`. Single numbers apply to
#'   every instrument.
#' @param violation_pattern A [spliv_pattern()] or [spliv_spillover()]. Without
#'   one, the direct effect is the same everywhere.
#' @param bpe_design A [bpe_design()], needed for `method = "bpe"`.
#' @param scale_instrument `"residual_sd"`, the default, or `"none"` to express
#'   `delta` per unit of the instrument.
#' @param level Confidence level.
#'
#' @return An object of class `spliv_fit`, a list that includes
#' \describe{
#'   \item{`estimates`}{The 2SLS estimate and standard error of each treatment,
#'     and the interval that allows for the direct effect. For `"ltz"`, the
#'     estimate and standard error also account for the prior.}
#'   \item{`first_stage`}{First-stage F statistics.}
#'   \item{`anderson_rubin`}{For `"ar"`, the `p_value` of the test of no effect,
#'     which is the largest one across the direct effects, and the confidence
#'     `set`. When the instrument is weak, the set can be infinite or consist of
#'     two ranges, and the interval in `estimates` covers both.}
#'   \item{`violation_pattern`}{The name and `effective_weight` of the pattern:
#'     how far it shifts the estimate relative to a uniform direct effect of the
#'     same average size.}
#'   \item{`bpe`}{For a BPE design, the first stages inside and outside the
#'     subset.}
#' }
#' @references
#' Anderson, T. W., and Rubin, H. (1949). Estimation of the parameters of a
#' single equation in a complete system of stochastic equations. *Annals of
#' Mathematical Statistics*, 20(1), 46--63.
#'
#' Conley, T. G., Hansen, C. B., and Rossi, P. E. (2012). Plausibly exogenous.
#' *Review of Economics and Statistics*, 94(1), 260--272.
#' @export
#' @examples
#' set.seed(1)
#' d <- data.frame(unit = rep(1:50, each = 6), year = rep(1:6, 50), z = rnorm(300))
#' d$x <- d$z + rnorm(300)
#' d$y <- d$x + rnorm(300)
#' d$distance <- d$unit / 50
#'
#' spliv(y ~ x | z, d, fe = ~ unit + year, vcov = "cluster", cluster = ~ unit, delta = 0.1)
#'
#' remote <- spliv_pattern("Remote units", ~ distance)
#' spliv(y ~ x | z, d, fe = ~ unit + year, delta = 0.1, violation_pattern = remote)
#' spliv(y ~ x | z, d, fe = ~ unit + year, method = "ar", delta = 0.1, violation_pattern = remote)
spliv <- function(formula, data, fe = NULL, vcov = "iid", cluster = NULL,
                  method = c("uci", "ltz", "ar", "bpe"), delta = 0, prior = NULL,
                  violation_pattern = NULL, bpe_design = NULL,
                  scale_instrument = c("residual_sd", "none"), level = 0.95) {
  method <- match.arg(method)
  scale_instrument <- match.arg(scale_instrument)
  check_level(level)
  if (method == "bpe" && is.null(bpe_design)) {
    stop("`method = \"bpe\"` needs a `bpe_design`.")
  }
  if (!is.null(prior) && (method %in% c("uci", "ar") || !missing(delta))) {
    stop("`prior` is for `method = \"ltz\"`, instead of `delta`.")
  }

  design <- iv_design(formula, data, fe, vcov, cluster, bpe_design)
  if (method != "ar") {
    warn_if_weak(design)
  }
  effect <- direct_effect(design, violation_pattern, data, method, scale_instrument)
  terms <- sensitivity_terms(design, effect$G)
  instruments <- colnames(design$channel)
  ar <- NULL
  estimates <- if (method == "uci") {
    bounds <- uci_bounds(delta, instruments)
    lapply(terms, uci_row, bounds = bounds, level = level)
  } else if (method == "ar") {
    test <- ar_terms(design, effect$G)
    bounds <- uci_bounds(delta, instruments)
    ar <- list(p_value = ar_p_value(test, bounds), set = ar_set(test, bounds, level))
    list(ar_row(terms[[1L]], ar$set))
  } else {
    prior <- ltz_prior(prior, delta, instruments)
    lapply(terms, ltz_row, prior = prior, level = level)
  }

  structure(
    list(
      call = match.call(), method = method,
      estimates = do.call(rbind, estimates), delta = delta, prior = prior, level = level,
      vcov = design$errors$type, fe = fe, nobs = design$n, first_stage = design$first_stage,
      anderson_rubin = ar,
      violation_pattern = if (!is.null(violation_pattern)) {
        list(name = violation_pattern$name, effective_weight = effect$weight,
             effective_weight_by_instrument = effect$by_instrument)
      },
      bpe = if (!is.null(design$bpe)) design$bpe[c("name", "first_stage")],
      scale_instrument = scale_instrument
    ),
    class = "spliv_fit"
  )
}

# One row of results: `uci` keeps the 2SLS estimate and widens the interval
uci_row <- function(term, bounds, level) {
  interval <- uci_interval(term, bounds[, 1], bounds[, 2], level)
  data.frame(term = term$treatment, estimate = term$estimate, std.error = sqrt(term$Q[1, 1]),
             conf.low = interval[1], conf.high = interval[2])
}

# `ar` replaces the interval with the range of the Anderson-Rubin set
ar_row <- function(term, set) {
  data.frame(term = term$treatment, estimate = term$estimate, std.error = sqrt(term$Q[1, 1]),
             conf.low = min(set$lower), conf.high = max(set$upper))
}

# `ltz` moves the estimate by the prior mean and adds the prior variance
ltz_row <- function(term, prior, level) {
  estimate <- term$estimate - sum(term$shift * prior$mu)
  se <- sqrt(term$Q[1, 1] + drop(term$shift %*% prior$Omega %*% term$shift))
  z <- stats::qnorm((1 + level) / 2)
  data.frame(term = term$treatment, estimate = estimate, std.error = se,
             conf.low = estimate - z * se, conf.high = estimate + z * se)
}

uci_bounds <- function(delta, instruments) {
  q <- length(instruments)
  if (!is.numeric(delta)) {
    stop("`delta` must be a number.")
  }
  if (is.matrix(delta)) {
    bounds <- delta
  } else {
    if (!length(delta) %in% c(1L, q)) {
      stop("`delta` must be one number, or one per instrument (", paste(instruments, collapse = ", "), ").")
    }
    bounds <- cbind(-rep_len(delta, q), rep_len(delta, q))
  }
  if (any(dim(bounds) != c(q, 2L)) || !all(is.finite(bounds)) || any(bounds[, 1] > bounds[, 2])) {
    stop("`delta` must be a non-negative number, or a matrix with a lower and an upper bound for each instrument.")
  }
  bounds
}

ltz_prior <- function(prior, delta, instruments) {
  q <- length(instruments)
  if (is.null(prior)) {
    if (!is.numeric(delta) || !length(delta) %in% c(1L, q) || !all(is.finite(delta)) || any(delta < 0)) {
      stop("`delta` must be a non-negative number, or one per instrument.")
    }
    prior <- list(mu = 0, Omega = delta^2)
  }
  mu <- rep_len(prior$mu, q)
  Omega <- if (is.matrix(prior$Omega)) prior$Omega else diag(rep_len(prior$Omega, q), q)
  if (length(prior$mu) > q || any(dim(Omega) != q) || !all(is.finite(c(mu, Omega))) ||
      min(eigen(Omega, symmetric = TRUE)$values) < -1e-12) {
    stop("`prior` must be a list with a mean `mu` and a variance `Omega` for the ", q, " excluded instrument(s).")
  }
  list(mu = mu, Omega = Omega)
}

check_level <- function(level) {
  if (!is.numeric(level) || length(level) != 1L || !(level > 0 && level < 1)) {
    stop("`level` must be between 0 and 1.")
  }
}

warn_if_weak <- function(design) {
  weak <- design$first_stage[design$first_stage$F < 10, ]
  if (nrow(weak)) {
    warning("Weak first stage for ", paste0(weak$treatment, " (F = ", signif(weak$F, 3), ")", collapse = ", "),
            ". The intervals assume a strong first stage; `method = \"ar\"` does not.", call. = FALSE)
  }
}

#' @export
print.spliv_fit <- function(x, digits = 4, ...) {
  errors <- c(iid = "iid", hc1 = "HC1", cluster = "clustered", conley = "Conley")[[x$vcov]]
  cat("2SLS with ", if (x$method == "ar") "Anderson-Rubin" else toupper(x$method), " intervals (", x$nobs, " observations, ", errors, " standard errors)\n", sep = "")
  if (is.numeric(x$delta) && any(x$delta != 0)) {
    cat("  Direct effect: ", paste(signif(x$delta, digits), collapse = ", "), " per ",
        if (x$scale_instrument == "none") "unit" else "standard deviation", " of the instrument\n", sep = "")
  }
  if (!is.null(x$violation_pattern)) {
    cat("  Pattern: ", x$violation_pattern$name, ", effective weight ",
        signif(x$violation_pattern$effective_weight, digits), "\n", sep = "")
  }
  if (!is.null(x$bpe)) {
    first <- signif(x$bpe$first_stage$estimate, digits)
    cat("  Subset: ", x$bpe$name, "; first stage ", first[1], " inside and ", first[2], " outside\n", sep = "")
  }
  cat("  First-stage F: ", paste(signif(x$first_stage$F, digits), collapse = ", "), "\n\n", sep = "")
  print(x$estimates, digits = digits, row.names = FALSE)
  if (!is.null(x$anderson_rubin)) {
    set <- x$anderson_rubin$set
    cat("\n  Anderson-Rubin p-value for no effect: ", signif(x$anderson_rubin$p_value, digits), "\n", sep = "")
    if (nrow(set) > 1L) {
      cat("  Confidence set: ", paste0("[", signif(set$lower, digits), ", ", signif(set$upper, digits), "]", collapse = " and "), "\n", sep = "")
    }
  }
  invisible(x)
}
