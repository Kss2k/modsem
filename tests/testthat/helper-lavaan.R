# Workarounds for bugs in our dependencies, so that they don't show up as
# failures in modsem's own test suite.

# lavaan (>= 0.7-4) renamed the entries of `lavoptions$optim.bounds` to
# snake_case and added `upper_factor_between` (see
# `lavaan:::lav_options_optim_bounds_names()`), but `lav_pt_add_bounds()` still
# reads `optim_bounds$upper_factor`. When that entry is absent, R's partial
# matching resolves it to `upper_factor_between` instead, which emits
#   partial match of 'upper_factor' to 'upper_factor_between'
# whenever `options(warnPartialMatchDollar = TRUE)` is set -- which is how the
# tests are run in CI. The warning is raised inside lavaan and there is nothing
# we can do about it from here, so muffle it where it would otherwise trip
# `expect_no_warning()`/`expect_no_condition()`.
#
# Deliberately matched on the exact message, so that partial matches from our
# own code (which is what `warnPartialMatchDollar` is enabled for) still fail.
LAV_PARTIAL_MATCH_BUG <- "^partial match of 'upper_factor' to 'upper_factor_between'$"

ignore_partial_match <- function(expr) {
  withCallingHandlers(
    expr,
    warning = function(w) {
      if (grepl(LAV_PARTIAL_MATCH_BUG, conditionMessage(w))) {
        invokeRestart("muffleWarning")
      }
    }
  )
}
