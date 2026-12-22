correctStdSolutionPI <- function(object, parTable.std) {
  # Function for correcting the standardized solution for interaction terms
  # lavaan standardizes the interaction term (X:Z) to have a variance of 1,
  # which is not correct if cov(X, Z) != 0.
  parTable <- parameter_estimates(object)
  intTerms <- object$elementsInProdNames
  cols <- c("est", "se", "ci.lower", "ci.upper")
  cols <- intersect(cols, names(parTable.std))

  vcov <- modsem_inspect(object, what = "cov.all")

  is.multigroup <- "group" %in% colnames(parTable)
  parTable      <- addMissingGroups(parTable)
  parTable.std  <- addMissingGroups(parTable.std)
  groups        <- getGroupsParTable(parTable)

  parTable.std.new <- NULL

  for (g in groups) {
    vcov.g <- if (is.multigroup) vcov[[g]] else vcov

    parTable.g.std <- parTable.std[parTable$group == g, , drop = FALSE]

    mod_stopif(!"est" %in% cols,
           "The parTable must contain the 'est' column for the standardized solution.")

    for (xz in names(intTerms)) {
      elems <- intTerms[[xz]]

      # lavaan scales xz by sd(xz), while it should be scaled by the product
      # of the standard deviations of its elements. sdXZ is the (correctly)
      # standardized sd(xz)
      sdXZ <- sqrt(vcov.g[xz, xz]) / prod(sqrt(diag(vcov.g)[elems]))

      # Correct parTable.g.std
      # We apply scaling factors to the parameters and the standard errors.
      # In theory we should use the delta method to calculate the new standard errors
      # but in practice it shouldn't really matter...
      requalXZ <- parTable.g.std$rhs == xz
      lequalXZ <- parTable.g.std$lhs == xz
      isCov    <- parTable.g.std$op == "~~"
      isCoef   <- parTable.g.std$op == "~"

      isCovTerm  <- xor(lequalXZ, requalXZ) & isCov
      isCoefTerm <- requalXZ & isCoef
      isVarTerm  <- lequalXZ & requalXZ & isCov

      # Scaling factors
      scalefVar  <- sdXZ^2
      scalefCoef <- 1 / sdXZ
      scalefCov  <- sdXZ

      # Apply
      parTable.g.std[isCovTerm, cols]  <- parTable.g.std[isCovTerm, cols]  * scalefCov
      parTable.g.std[isCoefTerm, cols] <- parTable.g.std[isCoefTerm, cols] * scalefCoef
      parTable.g.std[isVarTerm, cols]  <- parTable.g.std[isVarTerm, cols]  * scalefVar
    }

    etas <- unique(parTable.g.std[parTable.g.std$op == "~", "lhs"])
    varEtas <- calcVarParTable(etas, parTable.g.std)

    mod_warnif(
      any(abs(varEtas - 1) > 1e-10),
      paste0("Some variances are not equal to 1! ",
      "This indicates that the solution was not standardized correctly!")
    )

    parTable.std.new <- rbind(parTable.std.new, parTable.g.std)
  }

  # Recalculate custom parameters
  constrExprs <- sortConstrExprsFinalPt(parTable.std) # not .new

  errorWarning <- function(e) {
    mod_msg_warn(paste0("Calculation of custom parameter failed: ", e))
    NA
  }

  for (i in seq_len(NROW(constrExprs))) {
    row <- constrExprs[i, , drop=FALSE]

    expr      <- parse(text=constrExprs[i, "rhs"])
    labelList <- parTableLabelsToList(parTable.std.new) # must be updated for each iteration

    oldVal <- row$est
    newVal <- tryCatch(eval(expr, envir = labelList), error = errorWarning)

    ratio  <- newVal / oldVal
    values <- row[ , cols]

    row[, cols] <- values * ratio

    parTable.std.new <- rbind(parTable.std.new, row)
  }

  if (!is.multigroup)
    parTable.std.new <- parTable.std.new[colnames(parTable.std.new) != "group"]

  attr(parTable.std.new, "var.etas") <- varEtas
  parTable.std.new
}
