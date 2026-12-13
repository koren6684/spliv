# The legacy sp_*() functions are deprecated in 0.3.0. Tests that exercise
# them run with the deprecation warning silenced; test-deprecation.R checks
# that the warning fires.
options(spliv.silence_deprecation = TRUE)
