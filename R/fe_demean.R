.build_fe_frame <- function(fe_fml, data) {
  if (is.null(fe_fml)) return(NULL)
  if (!inherits(fe_fml, "formula")) {
    stop("`fe` must be a one-sided formula, e.g. ~ gid + ym")
  }
  fe_df <- stats::model.frame(fe_fml, data = data, na.action = stats::na.pass)
  if (ncol(fe_df) < 1) {
    stop("`fe` did not produce any fixed-effect dimensions.")
  }
  fe_df
}

.demean_fixest <- function(y, X, Z, W = NULL, fe_fml, data) {
  fe_df <- .build_fe_frame(fe_fml, data)
  if (!requireNamespace("fixest", quietly = TRUE)) {
    stop("Package 'fixest' is required for fe_engine='fixest'.")
  }

  yd <- fixest::demean(as.numeric(y), fe_df)
  Xd <- if (is.null(X) || ncol(X) == 0) X else fixest::demean(as.matrix(X), fe_df)
  Zd <- if (is.null(Z) || ncol(Z) == 0) Z else fixest::demean(as.matrix(Z), fe_df)
  Wd <- if (is.null(W) || ncol(W) == 0) W else fixest::demean(as.matrix(W), fe_df)

  list(y = as.numeric(yd), X = Xd, Z = Zd, W = Wd, fe_df = fe_df)
}

.demean_lfe <- function(y, X, Z, W = NULL, fe_list) {
  if (!requireNamespace("lfe", quietly = TRUE)) {
    stop("Package 'lfe' is required for fe_engine='lfe'.")
  }
  if (is.null(fe_list) || length(fe_list) == 0) {
    stop("`fe_list` must contain at least one fixed-effect id.")
  }
  fl <- as.data.frame(fe_list, stringsAsFactors = FALSE)

  items <- list(y = as.numeric(y), X = as.matrix(X), Z = as.matrix(Z))
  if (!is.null(W)) {
    items$W <- as.matrix(W)
  }
  out <- lfe::demeanlist(items, fl = fl)

  list(
    y = as.numeric(out$y),
    X = out$X,
    Z = out$Z,
    W = out$W %||% W,
    fe_df = fl
  )
}

# Fixed-effect parameters absorbed by demeaning --------------------------------
# The count follows fixest's default (ssc(K.fixef = "nonnested", K.exact =
# FALSE)): the levels of every fixed-effect dimension, minus one for each
# dimension beyond the first. Under clustered errors a dimension nested in the
# clusters (each of its levels inside one cluster) is not counted; when every
# dimension is nested, one parameter remains, as in fixest.
.fe_df_count <- function(fe_frame, vcov = "iid", cluster_id = NULL, rows = NULL) {
  if (is.null(fe_frame) || !NCOL(fe_frame)) {
    return(0)
  }
  fe_frame <- as.data.frame(fe_frame)
  if (!is.null(rows)) {
    fe_frame <- fe_frame[rows, , drop = FALSE]
    if (!is.null(cluster_id)) {
      cluster_id <- cluster_id[rows]
    }
  }
  codes <- lapply(fe_frame, function(f) match(f, unique(f)))
  sizes <- vapply(codes, function(f) as.numeric(max(f)), numeric(1))
  count <- sum(sizes) - (length(sizes) - 1)
  if (identical(vcov, "cluster") && !is.null(cluster_id)) {
    g <- match(cluster_id, unique(cluster_id))
    nested <- vapply(codes, function(f) {
      pairs <- unique(cbind(f, g))
      !anyDuplicated(pairs[, 1])
    }, logical(1))
    if (all(nested)) {
      return(1)
    }
    count <- max(1, count - sum(sizes[nested] - 1))
  }
  count
}
