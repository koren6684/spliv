# Columns referenced inside ggplot2::aes() in the plot methods
utils::globalVariables(c("delta", "method", "conf.low", "conf.high", "estimate",
                         "x", "y", "bound", "excludes_zero",
                         "xmin", "xmax", "ymin", "ymax"))

# Deprecation of the legacy sp_*() interface ----------------------------------
# Warns when a user calls a legacy function directly. Calls from inside the
# package (for example, plot.spliv_fit()) stay silent. Tests that exercise the
# legacy functions can set options(spliv.silence_deprecation = TRUE).
.spliv_deprecated <- function(old, new) {
  if (isTRUE(getOption("spliv.silence_deprecation", FALSE))) {
    return(invisible(NULL))
  }
  caller <- parent.frame(2)
  if (identical(topenv(caller), topenv(environment()))) {
    return(invisible(NULL))
  }
  .Deprecated(
    msg = paste0(
      "`", old, "` is deprecated as of spliv 0.3.0 and will be removed in the next release. ",
      "Use ", new, " instead."
    )
  )
}
