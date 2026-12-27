## Standard errors: iid, heteroskedasticity-robust (HC1), clustered, or Conley

# What the user asked for, with the columns it needs (one row per row of data)
error_structure <- function(vcov, cluster, data) {
  if (inherits(vcov, "spliv_conley")) {
    needed <- unlist(vcov[c("lat", "lon", "unit", "time")])
    missing_vars <- setdiff(needed, names(data))
    if (length(missing_vars)) {
      stop("Not found in `data`: ", paste(missing_vars, collapse = ", "))
    }
    return(list(type = "conley", spec = vcov, data = data[unique(needed)]))
  }
  type <- match.arg(vcov, c("iid", "hc1", "cluster"))
  if (type != "cluster") {
    return(list(type = type))
  }
  if (is.null(cluster)) {
    stop("`vcov = \"cluster\"` needs `cluster`, for example ~ state.")
  }
  if (inherits(cluster, "formula")) {
    cluster <- stats::model.frame(cluster, data, na.action = stats::na.pass)
    if (ncol(cluster) != 1L) {
      stop("`cluster` must name one variable.")
    }
    cluster <- cluster[[1L]]
  }
  if (length(cluster) != nrow(data)) {
    stop("`cluster` must have one value per row of `data`.")
  }
  list(type = type, data = data.frame(id = cluster))
}

# The same, for the rows of the estimation sample
align_errors <- function(errors, rows) {
  sample <- errors$data[rows, , drop = FALSE]
  if (errors$type == "cluster") {
    errors$id <- match(sample$id, unique(sample$id))
    if (max(errors$id) < 2L) {
      stop("Clustered standard errors need at least two clusters.")
    }
  }
  if (errors$type == "conley") {
    errors$kernel <- conley_kernel(errors$spec, sample)
  }
  errors$data <- NULL
  errors
}

# Sum of S_i S_j' over the pairs of observations that may be correlated
meat <- function(S, errors) {
  switch(errors$type,
    cluster = crossprod(rowsum(S, errors$id, reorder = FALSE)),
    conley = conley_meat(S, errors$kernel),
    crossprod(S)
  )
}

# Small-sample factors, as in fixest; `k` is the number of parameters, including
# the controls and fixed effects
small_sample <- function(errors, n, k) {
  df <- max(1, n - k)
  switch(errors$type,
    iid = 1 / df,
    hc1 = n / df,
    cluster = {
      clusters <- max(errors$id)
      clusters / (clusters - 1) * (n - 1) / df
    },
    conley = 1
  )
}
