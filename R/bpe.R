#' Estimate the direct effect from a subset with a different first stage
#'
#' Describes a Beyond Plausibly Exogenous (BPE) design. The researcher names, in
#' advance, a subset in which the instrument moves the treatment less than it
#' does elsewhere. The direct effect of the instrument is then estimated jointly
#' with the effect of the treatment, assuming that the direct effect is the same
#' inside and outside the subset.
#'
#' The model is `y = beta x + gamma z + controls + u`, with the instrument
#' outside the subset as the excluded instrument. It does not need a first stage
#' of zero in the subset, only one that differs from the first stage elsewhere.
#' Controls and fixed effects are estimated separately in the two groups.
#'
#' Use the design with `spliv(method = "bpe")`. With `method = "uci"` or
#' `"ltz"`, `delta` is how much larger the direct effect may be outside the
#' subset than inside it.
#'
#' @param name A short name.
#' @param subset The subset: a one-sided formula such as `~ cropland == 0`, a
#'   function of the data, or a logical vector with one value per row.
#' @param rationale Why the direct effect should be the same inside and outside
#'   the subset.
#'
#' @return An object of class `spliv_bpe_design`.
#' @references
#' van Kippersluis, H., and Rietveld, C. A. (2018). Beyond plausibly exogenous.
#' *The Econometrics Journal*, 21(3), 316--331.
#' @export
#' @examples
#' bpe_design("No cropland", ~ cropland == 0,
#'            rationale = "Drought affects pastoral conflict similarly in both areas.")
bpe_design <- function(name, subset, rationale) {
  if (!inherits(subset, "formula") && !is.function(subset) && !is.logical(subset)) {
    stop("`subset` must be a one-sided formula, a function of the data, or a logical vector.")
  }
  if (!is.character(rationale) || !nzchar(rationale)) {
    stop("`rationale` must say why the direct effect should be the same inside and outside the subset.")
  }
  structure(list(name = name, subset = subset, rationale = rationale), class = "spliv_bpe_design")
}

bpe_subset <- function(bpe, data) {
  if (!inherits(bpe, "spliv_bpe_design")) {
    stop("`bpe_design` must come from bpe_design().")
  }
  rule <- bpe$subset
  s <- if (is.function(rule)) {
    rule(data)
  } else if (inherits(rule, "formula")) {
    eval(rule[[2L]], data, environment(rule))
  } else {
    rule
  }
  if (!is.logical(s) || length(s) != nrow(data)) {
    stop("The BPE subset `", bpe$name, "` must give TRUE or FALSE for every row of `data`.")
  }
  s
}

# The instrument becomes a control, and the instrument outside the subset
# becomes the excluded instrument
bpe_joint_design <- function(design, bpe, in_subset) {
  z <- design$Z[, 1]
  design$bpe <- list(name = bpe$name, in_subset = in_subset,
                     first_stage = bpe_first_stage(design, in_subset))
  design$channel <- cbind(z * !in_subset)
  colnames(design$channel) <- colnames(design$Z)

  design$nuisance$W <- cbind(design$nuisance$W, z)
  design$nuisance$qr <- qr(design$nuisance$W)
  design$y <- qr.resid(design$nuisance$qr, design$y)
  design$X <- qr.resid(design$nuisance$qr, design$X)
  design$Z <- qr.resid(design$nuisance$qr, design$channel)
  design
}

# First stage of the instrument inside and outside the subset
bpe_first_stage <- function(design, in_subset) {
  Z <- cbind(inside = design$Z[, 1] * in_subset, outside = design$Z[, 1] * !in_subset)
  x <- design$X[, 1]
  szz <- colSums(Z^2)
  b <- drop(crossprod(Z, x)) / szz
  e <- drop(x - Z %*% b)
  V <- if (design$errors$type == "iid") sum(e^2) / szz else diag(meat(Z * e, design$errors)) / szz^2
  k <- 2 + ncol(design$nuisance$W) + design$n_fe
  data.frame(rows = c(sum(in_subset), sum(!in_subset)), estimate = b,
             std.error = sqrt(small_sample(design$errors, design$n, k) * V))
}
