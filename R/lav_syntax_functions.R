# function for finding index for matching ) to a function call
findFunctionEnd <- function(listTokens, i = 1) {
  if (i > length(listTokens)) {
    mod_msg_stop("No matching parenthesis for function call")

  } else if (listTokens[[i]] == ")") {
    return(i)

  } else {
    findFunctionEnd(listTokens, i + 1)
  }
}


LavEqual <- function(string) {
  if (!is.character(string)) {
    mod_msg_stop(paste0("Expected argument in equal() to be string, got: ", string))
  } else if (length(string) > 1) {
    mod_msg_stop(paste0("Expected a single string in equal(), got: ", string))
  }
  paste0("equal(\"", string, "\")")
}


LavStart <- function(number) {
  if (!is.numeric(number)) {
    mod_msg_stop(paste0("Expected argument in start() to be string, got: ", number))
  } else if (length(number) > 1) {
    mod_msg_stop(paste0("Expected a single number in start(), got: ", number))
  }
  paste0("start(", number, ")")
}


LavRv <- function(x) {
  paste0("rv(", as.character(substitute(x)), ")")
}


LavPrior <- function(x) {
  # The argument is not evaluated, as it contains a (e.g., Mplus) prior
  # distribution, such as `N(0, 1)`
  x <- substitute(x)
  if (!is.character(x)) x <- paste0(deparse(x), collapse = "")
  paste0("prior(\"", x, "\")")
}


LavConcat <- function(...) {
  as.character(substitute(expression(c(...))))[[2]]
}


modEnv <- rlang::env(
  equal   = LavEqual,
  start   = LavStart,
  c       = LavConcat,
  rv      = LavRv,
  prior   = LavPrior
)


addLavSyntaxFunctionToParser <- function(nm, func) {
  modEnv[[nm]] <- func
}
