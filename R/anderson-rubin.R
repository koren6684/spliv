## Anderson-Rubin tests that allow for a direct effect
##
## For an effect beta of the treatment and a direct effect theta, the test asks
## whether the instrument still predicts y - beta x - theta G. With the
## coefficients b of (y, -x, -G) on the instrument and their variance V, the
## statistic is (u'b)^2 / u'Vu for u = (1, beta, theta). The pairs that are not
## rejected are those with u'Cu <= 0, where C = bb' - qV and q is the critical
## value. All results follow from this quadratic form without a search.

ar_terms <- function(design, G) {
  if (ncol(design$X) != 1L || ncol(design$Z) != 1L) {
    stop("`method = \"ar\"` needs one treatment and one excluded instrument.")
  }
  z <- design$Z[, 1]
  M <- cbind(design$y, -design$X[, 1], -net_of(G, design$nuisance))
  b <- drop(crossprod(M, z)) / sum(z^2)
  E <- M - outer(z, b)
  V <- if (design$errors$type == "iid") crossprod(E) / sum(z^2) else meat(z * E, design$errors) / sum(z^2)^2
  V <- small_sample(design$errors, design$n, 1 + design$n_controls) * V
  if (design$errors$type == "conley") {
    V <- positive_semidefinite(V)
  }
  list(b = unname(b), V = unname(V))
}

ar_form <- function(ar, level) {
  tcrossprod(ar$b) - stats::qchisq(level, 1) * ar$V
}

# Effects of the treatment that are not rejected for some direct effect between
# the bounds: one range, or two when the instrument is weak
ar_set <- function(ar, bounds, level) {
  C <- ar_form(ar, level)
  at <- function(theta) quadratic_roots(C[2, 2], C[1, 2] + C[2, 3] * theta, C[1, 1] + 2 * C[1, 3] * theta + C[3, 3] * theta^2)
  # The set can only end where a bound binds or where one direct effect is left
  ends <- c(at(bounds[1]), at(bounds[2]),
            quadratic_roots(C[2, 3]^2 - C[2, 2] * C[3, 3], C[1, 3] * C[2, 3] - C[1, 2] * C[3, 3], C[1, 3]^2 - C[1, 1] * C[3, 3]))
  ends <- sort(unique(ends))
  if (!length(ends)) {
    return(data.frame(lower = -Inf, upper = Inf))
  }

  between <- (ends[-1] + ends[-length(ends)]) / 2
  beta <- c(ends[1] - abs(ends[1]) - 1, between, ends[length(ends)] + abs(ends[length(ends)]) + 1)
  value <- function(theta) C[1, 1] + 2 * C[1, 2] * beta + C[2, 2] * beta^2 + 2 * (C[1, 3] + C[2, 3] * beta) * theta + C[3, 3] * theta^2
  best <- if (C[3, 3] > 0) pmin(pmax(-(C[1, 3] + C[2, 3] * beta) / C[3, 3], bounds[1]), bounds[2]) else bounds[1]
  kept <- rle(pmin(value(bounds[1]), value(bounds[2]), value(best)) <= 0)
  last <- cumsum(kept$lengths)
  first <- last - kept$lengths + 1L
  data.frame(lower = c(-Inf, ends)[first[kept$values]], upper = c(ends, Inf)[last[kept$values]])
}

# Largest p-value of the test of no effect across the direct effects
ar_p_value <- function(ar, bounds) {
  statistic <- function(theta) {
    (ar$b[1] + theta * ar$b[3])^2 / (ar$V[1, 1] + 2 * theta * ar$V[1, 3] + theta^2 * ar$V[3, 3])
  }
  explains_all <- -ar$b[1] / ar$b[3]
  if (is.finite(explains_all) && explains_all >= bounds[1] && explains_all <= bounds[2]) {
    return(1)
  }
  stats::pchisq(min(statistic(bounds[1]), statistic(bounds[2])), 1, lower.tail = FALSE)
}

# Smallest direct effect at which no effect of the treatment is not rejected
ar_tipping_point <- function(ar, level) {
  C <- ar_form(ar, level)
  if (C[1, 1] <= 0) {
    return(0)
  }
  roots <- quadratic_roots(C[3, 3], C[1, 3], C[1, 1])
  if (length(roots)) min(abs(roots)) else Inf
}

# Real solutions of a x^2 + 2 b x + c = 0
quadratic_roots <- function(a, b, c) {
  if (a == 0) {
    return(if (b == 0) numeric(0) else -c / (2 * b))
  }
  d <- b^2 - a * c
  if (d < 0) {
    return(numeric(0))
  }
  s <- -(b + (if (b < 0) -1 else 1) * sqrt(d))
  if (s == 0) 0 else c(s / a, c / s)
}
