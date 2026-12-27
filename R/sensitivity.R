## Sensitivity to a direct effect of the instruments
##
## Suppose the instruments have a direct effect G gamma on the outcome. The 2SLS
## estimate of treatment j and its variance are then exact functions of gamma:
##   estimate(gamma) = beta_j - A_j gamma,         A = P'G
##   variance(gamma) = (1, -gamma)' Q_j (1, -gamma),
## where Q_j is the variance of the scores of the residuals and of G net of the
## controls, the fixed effects and its shift of the estimate.
## The square root of the variance is convex in gamma, so the widest interval
## over a box of values is always found at one of its corners.

sensitivity_terms <- function(design, G) {
  A <- crossprod(design$P, G)
  R <- cbind(design$resid, net_of(G, design$nuisance) - design$X %*% A)
  scale <- small_sample(design$errors, design$n, ncol(design$X) + design$n_controls)
  lapply(seq_len(ncol(design$X)), function(j) {
    p <- design$P[, j]
    Q <- if (design$errors$type == "iid") sum(p^2) * crossprod(R) else meat(p * R, design$errors)
    Q <- scale * Q
    if (design$errors$type == "conley") {
      Q <- positive_semidefinite(Q)
    }
    list(treatment = colnames(design$X)[j], estimate = design$beta[[j]], shift = A[j, ], Q = unname(Q))
  })
}

# Conley kernels do not guarantee a positive semidefinite matrix
positive_semidefinite <- function(Q) {
  e <- eigen(Q, symmetric = TRUE)
  if (min(e$values) >= -1e-8 * max(1, abs(e$values))) {
    return(Q)
  }
  warning("The Conley covariance matrix is not positive semidefinite; its negative eigenvalues ",
          "were set to zero. A Bartlett kernel or another cutoff may avoid this.", call. = FALSE)
  e$vectors %*% (pmax(e$values, 0) * t(e$vectors))
}

# Estimates and standard errors at each row of `gamma`
at_gamma <- function(term, gamma) {
  g <- cbind(1, -gamma)
  list(estimate = term$estimate - drop(gamma %*% term$shift),
       std.error = sqrt(pmax(0, rowSums((g %*% term$Q) * g))))
}

# Union of the intervals for every gamma between `lower` and `upper`
uci_interval <- function(term, lower, upper, level) {
  corners <- as.matrix(expand.grid(Map(c, lower, upper)))
  at <- at_gamma(term, corners)
  z <- stats::qnorm((1 + level) / 2)
  c(min(at$estimate - z * at$std.error), max(at$estimate + z * at$std.error))
}

# Smallest delta at which the interval includes zero: 0 if it already does, and
# Inf if the direct effect does not move the estimate
tipping_point <- function(term, method, level) {
  z <- stats::qnorm((1 + level) / 2)
  se <- sqrt(term$Q[1, 1])
  distance <- abs(term$estimate) - z * se
  if (distance <= 0) {
    return(0)
  }
  if (max(abs(term$shift)) == 0) {
    return(Inf)
  }
  if (method == "ltz") {
    return(sqrt((term$estimate / z)^2 - se^2) / sqrt(sum(term$shift^2)))
  }
  one <- rep(1, length(term$shift))
  gap <- function(delta) {
    ends <- uci_interval(term, -delta * one, delta * one, level)
    if (term$estimate > 0) ends[1] else -ends[2]
  }
  upper <- distance / sum(abs(term$shift))
  stats::uniroot(gap, c(0, upper), extendInt = "downX", tol = 1e-10 * upper)$root
}

# Anderson-Rubin confidence set for one treatment and one instrument, which does
# not need a strong first stage
anderson_rubin <- function(design, level) {
  z <- design$Z[, 1]
  M <- cbind(design$y, design$X[, 1])
  b <- drop(crossprod(M, z)) / sum(z^2)
  E <- M - outer(z, b)
  V <- if (design$errors$type == "iid") crossprod(E) / sum(z^2) else meat(z * E, design$errors) / sum(z^2)^2
  V <- small_sample(design$errors, design$n, 1 + design$n_controls) * V
  if (design$errors$type == "conley") {
    V <- positive_semidefinite(V)
  }
  # beta is in the set when (b1 - beta b2)^2 <= q (V11 - 2 beta V12 + beta^2 V22)
  q <- stats::qchisq(level, 1)
  a2 <- b[2]^2 - q * V[2, 2]
  a1 <- b[1] * b[2] - q * V[1, 2]
  a0 <- b[1]^2 - q * V[1, 1]
  root <- suppressWarnings(sort((a1 + c(-1, 1) * sqrt(a1^2 - a2 * a0)) / a2))
  if (!length(root)) {
    return(data.frame(lower = -Inf, upper = Inf))
  }
  if (a2 > 0) data.frame(lower = root[1], upper = root[2]) else
    data.frame(lower = c(-Inf, root[2]), upper = c(root[1], Inf))
}
