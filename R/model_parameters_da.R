# Global variables
NAMES_PAR_MATRICES <- c("lambdaX", "lambdaY", "gammaXi", "gammaEta",
                      "thetaDelta", "thetaEpsilon", "W", "T", "phi", "A",
                      "covZetaXi", "psi", "tauX", "tauY", "alpha", "beta0",
                      "omegaEtaXi", "omegaXiXi")
NAMES_PAR_MATRICES_COV <- c("gamma", "psi")


createTheta <- function(model, start = NULL, parTable.in = NULL) {
  THETA_LAB  <- NULL
  THETA_COV  <- NULL
  THETA_MAIN <- NULL

  n.groups   <- model$info$n.groups
  if (is.null(n.groups)) n.groups <- model$info$n.groups
  if (is.null(n.groups)) n.groups <- length(model$models)

  LABELS_MAIN_GROUPS <- vector("list", length = n.groups)
  LABELS_COV_GROUPS  <- vector("list", length = n.groups)

  unionByNames <- function(x, y) {
    new <- setdiff(names(y), names(x))
    if (length(new)) c(x, y[new]) else x
  }

  # The custom labels must all be added, before computing THETA_LAB_ALL
  for (g in seq_len(n.groups)) {
    submodel     <- model$models[[g]]
    thetaLabel.g <- createThetaLabel(submodel$labelMatrices,
                                     submodel$covModel$labelMatrices,
                                     model$params$constrExprs)
    THETA_LAB <- unionByNames(THETA_LAB, thetaLabel.g)
  }
  THETA_LAB_ALL <- calcThetaLabel(THETA_LAB, model$params$constrExprs)
  LAV_LAB       <- names(THETA_LAB_ALL)

  for (g in seq_len(n.groups)) {
    submodel <- model$models[[g]]
    etas <- submodel$info$etas

    listThetaCov <- createThetaCovModel(submodel$covModel)
    thetaCov     <- listThetaCov$theta
    lavLabelsCov <- listThetaCov$lavLabels

    M            <- submodel$matrices
    lambdaX      <- as.vector(M$lambdaX)
    lambdaY      <- as.vector(M$lambdaY)
    thetaDelta   <- as.vector(M$thetaDelta)
    thetaEpsilon <- as.vector(M$thetaEpsilon)
    W            <- as.vector(M$W)
    T            <- as.vector(M$T)
    phi          <- as.vector(M$phi)
    A            <- as.vector(M$A)
    covZetaXi    <- as.vector(M$covZetaXi)
    psi          <- as.vector(M$psi)
    tauX         <- as.vector(M$tauX)
    tauY         <- as.vector(M$tauY)
    alpha        <- as.vector(M$alpha)
    beta0        <- as.vector(M$beta0)
    gammaXi      <- as.vector(M$gammaXi)
    gammaEta     <- as.vector(M$gammaEta)
    omegaXiXi    <- as.vector(M$omegaXiXi)
    omegaEtaXi   <- as.vector(M$omegaEtaXi)

    allModelValues <- c(
      lambdaX      = lambdaX,
      lambdaY      = lambdaY,
      tauX         = tauX,
      tauY         = tauY,
      thetaDelta   = thetaDelta,
      thetaEpsilon = thetaEpsilon,
      W            = W,
      T            = T,
      phi          = phi,
      A            = A,
      covZetaXi    = covZetaXi,
      psi          = psi,
      alpha        = alpha,
      beta0        = beta0,
      gammaXi      = gammaXi,
      gammaEta     = gammaEta,
      omegaXiXi    = omegaXiXi,
      omegaEtaXi   = omegaEtaXi
    )

    lavLabelsMain <- createLavLabels(M, subset = is.na(allModelValues),
                                     etas = etas, parTable.in = parTable.in)

    thetaMain <- allModelValues[is.na(allModelValues)]
    thetaMain <- fillThetaIfStartNULL(start = start, theta = thetaMain,
                                      lavlab = lavLabelsMain)

    allLabels <- names(c(thetaCov, thetaMain))
    lavLabels <- combineLavLabels(lavLabelsMain = lavLabelsMain,
                                  lavLabelsCov = lavLabelsCov,
                                  currentLabels = allLabels,
                                  g = g)

    if (g > 1L) {
      .newnames <- \(nm) sprintf("%s.g%d", nm, g)

      # thetaLabel is labelled across the submodels, so the names don't change!
      names(thetaCov)    <- .newnames(names(thetaCov))
      names(thetaMain)   <- .newnames(names(thetaMain))
    }

    LABELS_MAIN_GROUPS[[g]] <- if (length(thetaMain)) names(thetaMain) else character(0)
    LABELS_COV_GROUPS[[g]]  <- if (length(thetaCov)) names(thetaCov) else character(0)

    THETA_COV  <- unionByNames(THETA_COV, thetaCov)
    THETA_MAIN <- unionByNames(THETA_MAIN, thetaMain)
    LAV_LAB    <- union(LAV_LAB, lavLabels)
  }

  THETA <- c(THETA_LAB, THETA_COV, THETA_MAIN)

  SELECT_THETA_LAB  <- vector("list", length = n.groups)
  SELECT_THETA_COV  <- vector("list", length = n.groups)
  SELECT_THETA_MAIN <- vector("list", length = n.groups)

  for (g in seq_len(n.groups)) {
    labelsMain.g <- LABELS_MAIN_GROUPS[[g]]
    labelsCov.g  <- LABELS_COV_GROUPS[[g]]

    selectTL <- seq_along(THETA_LAB) # available to all sub models
    selectTC <- which(names(THETA_COV) %in% labelsCov.g)
    selectTM <- which(names(THETA_MAIN) %in% labelsMain.g)

    # The selections must be offset by their respective location THETA as a whole
    # only selectTL doesn't need to be shifted, as it's at the start
    selectTC <- selectTC + length(THETA_LAB)
    selectTM <- selectTM + length(THETA_LAB) + length(THETA_COV)

    SELECT_THETA_LAB[[g]]  <- selectTL
    SELECT_THETA_COV[[g]]  <- selectTC
    SELECT_THETA_MAIN[[g]] <- selectTM
  }

  list(theta             = THETA,
       freeParams        = length(THETA),
       SELECT_THETA_LAB  = SELECT_THETA_LAB,
       SELECT_THETA_COV  = SELECT_THETA_COV,
       SELECT_THETA_MAIN = SELECT_THETA_MAIN,
       lavLabels         = LAV_LAB)
}


createThetaCovModel <- function(covModel, start = NULL) {
  M <- covModel$matrices

  psi   <- as.vector(M$psi)
  gamma <- as.vector(M$gamma)
  thetaCov <- c(psi = psi, gamma = gamma)

  lavLabelsCov <- createLavLabelsCov(M, subset = is.na(thetaCov))
  thetaCov <- thetaCov[is.na(thetaCov)]
  thetaCov <- fillThetaIfStartNULL(start = start, theta = thetaCov,
                                   lavlab = lavLabelsCov)

  list(theta = thetaCov, lavLabels = lavLabelsCov)
}


fillThetaIfStartNULL <- function(start,
                                 theta,
                                 lavlab = NULL,
                                 var = 1,
                                 cov = 0,
                                 meas = 0.7,
                                 mean = 0,
                                 reg = 0) {
  if (!is.null(start)) {
    return(theta)

  } else if (!is.null(lavlab)) {
    tryCatch({
      OP <- "~~|<~|=~|~1|~"
      op <- stringr::str_extract(lavlab, pattern = OP)
      lr <- stringr::str_split_fixed(lavlab, pattern = OP, n = 2)

      lhs <- lr[, 1]
      rhs <- lr[, 2]
      op[is.na(op)] <- "~"

      theta.filled                          <- theta
      theta.filled[op == "~"]               <- reg
      theta.filled[op == "=~"]              <- meas
      theta.filled[op == "~1"]              <- mean
      theta.filled[op == "<~"]              <- meas
      theta.filled[op == "~~" & lhs == rhs] <- var
      theta.filled[op == "~~" & lhs != rhs] <- cov
      theta.filled[is.na(theta.filled)]     <- reg

      theta.filled
    }, error = \(e)
        fillThetaIfStartNULL(start = start, theta = theta, lavlab = NULL)
    )
  } else {
    vapply(theta, FUN = function(x) stats::runif(1),
           FUN.VALUE = numeric(1L))
  }
}


fillModel <- function(model, theta, fillPhi = FALSE, method = "lms") {
  params.utils <- model$params

  if (is.null(names(theta)))
    names(theta) <- names(params.utils$theta)

  # labeled parameters
  thetaLabel <- NULL

  if (length(params.utils$SELECT_THETA_LAB)) {
    thetaLabel <- theta[params.utils$SELECT_THETA_LAB[[1L]]] # same for all groups
    thetaLabel <- suppressWarnings(calcThetaLabel(thetaLabel, params.utils$constrExprs))
  }

  for (g in seq_len(model$info$n.groups)) {
    submodel <- model$models[[g]]

    # cov model
    thetaCov <- NULL
    if (length(params.utils$SELECT_THETA_COV[[g]]))
      thetaCov <- theta[params.utils$SELECT_THETA_COV[[g]]]

    thetaMain <- theta[params.utils$SELECT_THETA_MAIN[[g]]]

    submodel$covModel <- fillCovModel(submodel$covModel, thetaCov, thetaLabel)
    submodel$matrices <- fillMainModel(submodel, thetaMain, thetaLabel,
                                       fillPhi = fillPhi, method = method)

    model$models[[g]] <- submodel
  }

  model
}


fillMainModel <- function(model, theta, thetaLabel, fillPhi = FALSE,
                          method = "lms") {
  xis      <- model$info$xis
  numXis   <- model$info$numXis
  numEtas  <- model$info$numEtas
  M        <- model$matrices
  covModel <- model$covModel

  lMatrices <- model$labelMatrices[NAMES_PAR_MATRICES]
  pMatrices <- M[NAMES_PAR_MATRICES]
  M[NAMES_PAR_MATRICES] <- fillMatricesLabels(pMatrices, lMatrices, thetaLabel)

  if (!is.null(model$covModel$matrices)) {
    M$phi <- M$A <- expectedCovModel(covModel, method = method, sortedXis = xis)

  } else if (method == "lms") {
    M$A <- fillNA_Matrix(M$A, theta = theta, pattern = "^A([0-9]*)")

  } else if (method == "qml") {
    M$phi <- fillSymmetric(M$phi, fetch(theta, "^phi"))

  }

  M$lambdaX      <- fillNA_Matrix(M$lambdaX, theta = theta, pattern = "^lambdaX")
  M$lambdaY      <- fillNA_Matrix(M$lambdaY, theta = theta, pattern = "^lambdaY")
  M$thetaDelta   <- fillSymmetric(M$thetaDelta, fetch(theta, "^thetaDelta"))
  M$thetaEpsilon <- fillSymmetric(M$thetaEpsilon, fetch(theta, "thetaEpsilon"))
  M$W            <- fillNA_Matrix(M$W, theta = theta, pattern = "^W")
  M$T            <- fillSymmetric(M$T, fetch(theta, "^T"))
  M$covZetaXi    <- fillNA_Matrix(M$covZetaXi, theta = theta, pattern = "^covZetaXi")
  M$psi          <- fillSymmetric(M$psi, fetch(theta, "^psi"))
  M$tauX         <- fillNA_Matrix(M$tauX, theta = theta, pattern = "^tauX")
  M$tauY         <- fillNA_Matrix(M$tauY, theta = theta, pattern = "^tauY")
  M$alpha        <- fillNA_Matrix(M$alpha, theta = theta, pattern = "^alpha")
  M$beta0        <- fillNA_Matrix(M$beta0, theta = theta, pattern = "^beta0")
  M$gammaEta     <- fillNA_Matrix(M$gammaEta, theta = theta, pattern = "^gammaEta")
  M$gammaXi      <- fillNA_Matrix(M$gammaXi, theta = theta, pattern = "^gammaXi")
  M$omegaXiXi    <- fillNA_Matrix(M$omegaXiXi, theta = theta, pattern = "^omegaXiXi")
  M$omegaEtaXi   <- fillNA_Matrix(M$omegaEtaXi, theta = theta, pattern = "^omegaEtaXi")

  if (fillPhi) {
    M$phi <- M$A %*% t(M$A)
  }
  M
}


fillCovModel <- function(covModel, theta, thetaLabel) {
  if (is.null(names(theta))) names(theta) <- names(covModel$theta)
  if (is.null(covModel$matrices)) return(covModel)
  M <- covModel$matrices

  lMatrices <- covModel$labelMatrices[NAMES_PAR_MATRICES_COV]
  pMatrices <- M[NAMES_PAR_MATRICES_COV]
  M[NAMES_PAR_MATRICES_COV] <- fillMatricesLabels(pMatrices, lMatrices, thetaLabel)

  M$psi   <- fillSymmetric(M$psi, fetch(theta, "^psi"))
  M$gamma <- fillNA_Matrix(M$gamma, theta = theta, pattern = "^gamma")

  covModel$matrices <- M
  covModel
}


fillNA_Matrix <- function(X, theta, pattern) {
  idx <- is.na(X) & !is.nan(X)
  values <- fetch(theta, pattern)

  mod_stopif(length(values) && sum(idx) != length(values),
    paste0("Mismatch when filling matrix for pattern `", pattern, "`: expected ",
           sum(idx), " values but got ", length(values))
  )

  mod_stopif(sum(idx) > 0 && length(values) == 0,
    paste0("No values found in theta vector for pattern `", pattern, "`.")
  )

  X[idx] <- values
  X
}


fillSymmetric <- function(mat, values) {
  idx <- is.na(mat) & !is.nan(mat)
  if (sum(idx) > 0 && length(values) == 0) {
    mod_msg_stop("No values provided to fill symmetric matrix.")
  }
  if (length(values) && length(values) != sum(idx)) {
    mod_msg_stop(paste0("Mismatch when filling symmetric matrix: expected ", sum(idx),
          " values but got ", length(values)))
  }
  mat[idx] <- values
  mat[upper.tri(mat)] <- t(mat)[upper.tri(mat)]
  mat
}


getParamBounds <- function(model) {
  lower <- rep(-Inf, model$params$freeParams)
  upper <- rep(Inf, model$params$freeParams)
  names(lower) <- names(upper) <- names(model$theta)

  parTable <- model$parTable
  BOUNDS <- parTable[canBeNumeric(parTable$rhs) & parTable$op %in%
                     BOUNDUARY_OPS, , drop = FALSE]
  bound.param <- BOUNDS$lhs
  bound.type  <- BOUNDS$op
  bound.value <- as.numeric(BOUNDS$rhs)

  upper.type    <- bound.type == "<"
  lower.type <- bound.type == ">"

  bound.upper <- structure(bound.value[upper.type],
                           names = bound.param[upper.type])
  bound.lower <- structure(bound.value[lower.type],
                           names = bound.param[lower.type])

  upper[names(bound.upper)] <- bound.upper
  lower[names(bound.lower)] <- bound.lower

  list(lower = lower, upper = upper)
}


checkStartingParams <- function(start, model) {
  if (length(start) != length(model$theta)) {
    mod_msg_stop("The length of the starting parameters does not match the number of parameters in the model")
  }
  if (is.null(names(start))) {
    names(start) <- names(model$theta)
  }
  if (!all(names(start) %in% names(model$theta))) {
    mod_msg_stop("The names of the starting parameters do not match the names of the parameters in the model")
  }

  NULL
}


calcPhiTheta <- function(theta, model, method) {
  if (method != "lms") return(theta)

  modFilled <- fillModel(theta = theta, model = model, method = method,
                         fillPhi = TRUE)

  for (g in seq_len(model$info$n.groups)) {
    select <- c(model$params$SELECT_THETA_LAB[[g]],
                model$params$SELECT_THETA_COV[[g]],
                model$params$SELECT_THETA_MAIN[[g]])

    theta.g      <- theta[select]
    submodFilled <- modFilled$models[[g]]
    submodel     <- model$models[[g]]

    if (!is.null(submodel$covModel$matrices)) {
      matEst <- submodFilled$covModel$matrices
      matLab <- submodel$covModel$labelMatrices
      matNA  <- submodel$covModel$matrices
    } else {
      matEst <- submodFilled$matrices
      matNA  <- submodel$matrices
      matLab <- submodel$labelMatrices
    }

    vals   <- as.vector(matEst$phi[is.na(matNA$A) & !is.nan(matNA$A)])
    labels <- as.vector(matLab$A)

    if (any(labels != "")) {
      allVals <- as.vector(matEst$phi)
      labVals <- allVals[labels != ""]
      labels  <- labels[labels != ""]
      missing <- setdiff(labels, names(theta))
      mod_stopif(length(missing),
             paste0("Missing labelled parameters in theta vector: ",
             paste(missing, collapse = ", ")))

      theta[select][labels] <- labVals
    }

    theta[select][grepl("^A([0-9]+)?$", names(theta[select]))] <- vals
  }

  theta
}


DA_BLOCKS = list(
  lambdaX      = 0,
  lambdaY      = 1,
  tauX         = 2,
  tauY         = 3,
  thetaDelta   = 4,
  thetaEpsilon = 5,
  A            = 6,
  psi          = 7,
  alpha        = 8,
  beta0        = 9,
  gammaXi      = 10,
  gammaEta     = 11,
  omegaXiXi    = 12,
  omegaEtaXi   = 13,
  W            = 14,
  T            = 15,
  phi          = 16,  # QML: free parameter; LMS: derived from A (not free)
  covZetaXi    = 17
)


SYMMETRIC_BLOCKS_DA = c(
  thetaDelta   = 4,
  thetaEpsilon = 5,
  psi          = 7,
  T            = 15,
  phi          = 16
)


getParamNamesMatrix <- function(mat, matname) {
  if (is.character(mat)) {
    c(mat)

  } else {
    M <- list()
    M[[matname]] <- mat
    names(unlist(M))
  }
}


getParamLocationsMatrices <- function(matrices, isFree = is.na, g = 1L, ignore.g.label = FALSE) {
  matrices <- matrices[intersect(names(matrices), names(DA_BLOCKS))]
  locations <- data.frame(param = NULL, block = NULL, row = NULL, col = NULL)
  for (blockname in names(matrices)) {
    X <- matrices[[blockname]]
    n <- nrow(X)
    m <- ncol(X)

    if (!any(isFree(X))) next

    params <- getParamNamesMatrix(mat = X, matname = blockname)
    block  <- DA_BLOCKS[[blockname]]
    rowidx <- matrix(seq_len(n) - 1, nrow = n, ncol = m, byrow = FALSE)
    colidx <- matrix(seq_len(m) - 1, nrow = n, ncol = m, byrow = TRUE)

    params <- params[isFree(X)]
    rowidx <- rowidx[isFree(X)]
    colidx <- colidx[isFree(X)]

    if (g > 1L && !ignore.g.label)
      params <- sprintf("%s.g%d", params, g)

    locationsBlock <- data.frame(
      param = params,
      group = g,
      block = block,
      row   = rowidx,
      col   = colidx,
      symmetric = as.integer(block %in% SYMMETRIC_BLOCKS_DA)
    )

    locations <- rbind(locations, locationsBlock)
  }

  locations
}


getGradientStruct <- function(model, theta, method = "lms") {
  tryCatch(
    getGradientStructSimple(model = model, theta = theta, method = method),
    error = function(e) {
      mod_msg_warn(paste0("Failed to compute gradient structure: ", e$message))

      list(
        locations   = NULL,
        Jacobian    = NULL,
        nlinDerivs  = NULL,
        evalTheta   = NULL,
        useFDGradient = TRUE, # may not be true, but we should behave as if it is
        isNonLinear = TRUE  # may not be true, but we should behave as if it is
      )
    }
  )
}


# Evaluate the A matrix (lower-Cholesky of xi covariance) produced by the
# covModel for group g at a given theta.  Cheap: no integration, just matrix
# algebra inside expectedCovModel().
evalCovModelA <- function(theta, submodel, params, g, method = "lms") {
  thetaLabel <- NULL
  if (length(params$SELECT_THETA_LAB)) {
    thetaLabel <- suppressWarnings(
      calcThetaLabel(theta[params$SELECT_THETA_LAB[[1L]]], params$constrExprs)
    )
  }

  thetaCov <- if (length(params$SELECT_THETA_COV[[g]]))
    theta[params$SELECT_THETA_COV[[g]]] else NULL

  filledCov <- fillCovModel(submodel$covModel, thetaCov, thetaLabel)
  expectedCovModel(filledCov, method = method, sortedXis = submodel$info$xis)
}


# locations data.frame for the lower-triangular A entries controlled by covModel.
getCovModelALocations <- function(submodel, g, method = "lms") {
  numXis <- submodel$info$numXis
  xis    <- submodel$info$xis
  matname <- if (identical(method, "qml")) "phi" else "A"
  block <- if (identical(method, "qml")) DA_BLOCKS[["phi"]] else DA_BLOCKS[["A"]]

  cov_dim  <- matrix(0L, nrow = numXis, ncol = numXis, dimnames = list(xis, xis))
  free_mask <- lower.tri(cov_dim, diag = TRUE)
  params    <- getParamNamesMatrix(mat = cov_dim, matname = matname)[free_mask]
  rowidx    <- (row(cov_dim) - 1L)[free_mask]
  colidx    <- (col(cov_dim) - 1L)[free_mask]

  if (g > 1L) params <- sprintf("%s.g%d", params, g)

  data.frame(
    param     = params,
    group     = g,
    block     = block,
    row       = rowidx,
    col       = colidx,
    symmetric = as.integer(block %in% SYMMETRIC_BLOCKS_DA),
    stringsAsFactors = FALSE
  )
}


# Recompute the A-matrix (block 6) columns of the Jacobian at the current
# theta.  expectedCovModel() involves nonlinear operations (Cholesky), so
# dA/dtheta is theta-dependent and must be refreshed at each gradient call.
refreshCovModelJacobian <- function(theta, model, Jacobian, method = NULL) {
  if (is.null(method))
    method <- model$params$gradientStruct$covModelMethod %||% "lms"

  locations <- model$params$gradientStruct$locations
  cov.block <- if (identical(method, "qml")) DA_BLOCKS[["phi"]] else DA_BLOCKS[["A"]]
  cov.locs  <- locations[locations$block == cov.block, , drop = FALSE]
  if (!NROW(cov.locs)) return(list(J = Jacobian))

  eps        <- (.Machine$double.eps)^(1/4)
  param.part <- rownames(Jacobian)

  for (g in seq_len(model$info$n.groups)) {
    submodel <- model$models[[g]]
    if (is.null(submodel$covModel$matrices)) next

    A.locs.g  <- cov.locs[cov.locs$group == g, , drop = FALSE]
    affecting <- c(model$params$SELECT_THETA_LAB[[1L]],
                   model$params$SELECT_THETA_COV[[g]])
    if (!length(affecting) || !NROW(A.locs.g)) next

    ri    <- A.locs.g$row + 1L
    ci    <- A.locs.g$col + 1L
    acols <- A.locs.g$param  # already carries the #N dedup suffix

    for (k.idx in affecting) {
      k_nm <- param.part[[k.idx]]
      tp <- theta; tp[[k.idx]] <- tp[[k.idx]] + eps
      tm <- theta; tm[[k.idx]] <- tm[[k.idx]] - eps
      Ap <- evalCovModelA(tp, submodel, model$params, g, method = method)
      Am <- evalCovModelA(tm, submodel, model$params, g, method = method)
      Jacobian[k_nm, acols] <- (Ap - Am)[cbind(ri, ci)] / (2 * eps)
    }
  }

  list(J = Jacobian)
}


# Second-order chain-rule term of the Hessian w.r.t. theta:
#   sum_l grad[l] * d^2 m_l / (dtheta dtheta')
# where m are the matrix-level parameters (gradientStruct$locations), and
# grad is the gradient w.r.t. m (ordered as the columns of the Jacobian).
# Only nonlinear constraints and the covModel have non-zero second derivatives.
# The full Hessian w.r.t. theta is then J %*% H %*% t(J) + this term.
secondOrderChainTerm <- function(theta, model, grad, method = NULL) {
  gradientStruct <- model$params$gradientStruct
  if (is.null(method))
    method <- gradientStruct$covModelMethod %||% "lms"

  k <- length(theta)
  T <- matrix(0.0, nrow = k, ncol = k, dimnames = list(names(theta), names(theta)))

  param.full <- stringr::str_split_i(colnames(gradientStruct$Jacobian),
                                     pattern = "#", i = 1L) # non-unique
  grad <- stats::setNames(as.vector(grad), colnames(gradientStruct$Jacobian))

  # Nonlinear constraints (analytical)
  nlinDerivsH <- gradientStruct$nlinDerivsH
  if (length(nlinDerivsH)) {
    THETA <- list2env(as.list(gradientStruct$evalTheta(theta)))

    for (dep in names(nlinDerivsH)) {
      grad.dep <- sum(grad[param.full == dep])
      if (grad.dep == 0) next

      for (a in names(nlinDerivsH[[dep]])) {
        for (b in names(nlinDerivsH[[dep]][[a]])) {
          if (!a %in% names(theta) || !b %in% names(theta)) next
          d2 <- eval(expr = nlinDerivsH[[dep]][[a]][[b]], envir = THETA)
          T[a, b] <- T[a, b] + grad.dep * d2
        }
      }
    }
  }

  # covModel (finite differences of the weighted A/phi entries.
  # Matrix algebra only, so this it's cheap
  locations <- gradientStruct$locations
  cov.block <- if (identical(method, "qml")) DA_BLOCKS[["phi"]] else DA_BLOCKS[["A"]]
  cov.locs  <- locations[locations$block == cov.block, , drop = FALSE]

  for (g in seq_len(model$info$n.groups)) {
    submodel <- model$models[[g]]
    if (is.null(submodel$covModel$matrices) || !NROW(cov.locs)) next

    A.locs.g  <- cov.locs[cov.locs$group == g, , drop = FALSE]
    affecting <- c(
      model$params$SELECT_THETA_LAB[[1L]],
      model$params$SELECT_THETA_COV[[g]]
    )

    if (!length(affecting) || !NROW(A.locs.g)) next

    w  <- grad[A.locs.g$param]
    ri <- A.locs.g$row + 1L
    ci <- A.locs.g$col + 1L

    s <- function(t) {
      A <- evalCovModelA(t, submodel, model$params, g, method = method)
      sum(w * A[cbind(ri, ci)])
    }

    add <- fdHessScalar(s, theta = theta, indices = affecting)
    T[affecting, affecting] <- T[affecting, affecting] + add
  }

  T
}


# Hessian of a scalar function w.r.t. theta[indices], by central differences
fdHessScalar <- function(f, theta, indices, relStep = .Machine$double.eps ^ (1/4)) {
  n  <- length(indices)
  h  <- relStep * pmax(abs(theta[indices]), 1)
  f0 <- f(theta)
  H  <- matrix(0.0, nrow = n, ncol = n)

  shift <- function(i, hi, j = NULL, hj = 0) {
    t <- theta
    t[indices[i]] <- t[indices[i]] + hi
    if (!is.null(j)) t[indices[j]] <- t[indices[j]] + hj
    f(t)
  }

  for (i in seq_len(n)) {
    H[i, i] <- (shift(i, h[i]) - 2 * f0 + shift(i, -h[i])) / h[i]^2

    for (j in seq_len(i - 1L)) {
      H[i, j] <- H[j, i] <- (
        (
          shift(i,  h[i], j,  h[j]) -
          shift(i,  h[i], j, -h[j]) -
          shift(i, -h[i], j,  h[j]) +
          shift(i, -h[i], j, -h[j])
        ) / (4 * h[i] * h[j])
      )
    }
  }

  H
}


getGradientStructSimple <- function(model, theta, method = "lms") {
  hasCovModel <- !is.null(model$models[[1L]]$covModel$matrices)

  parTable <- model$parTable
  parTable <- parTable[!parTable$op %in% BOUNDUARY_OPS, , drop = FALSE] # not relevant

  customParams <- parTable[parTable$op %in% c(":=", "=="), , drop = FALSE]
  for (i in seq_len(NROW(customParams))) {
    row <- customParams[i, , drop = FALSE]
    eq  <- sprintf("(%s)", row$rhs)
    pattern <- sprintf("(?<![A-Za-z0-9_\\.])%s(?![A-Za-z0-9_\\.])", row$lhs)

    mask <- parTable$op %in% CONSTRAINT_OPS
    parTable$rhs[mask] <- stringr::str_replace_all(
      parTable$rhs[mask], pattern = pattern, replacement = eq
    )
  }

  isConstraint <- parTable$op %in% CONSTRAINT_OPS & !canBeNumeric(parTable$rhs)
  constraints  <- parTable[isConstraint, ]
  restParTable <- parTable[!isConstraint, ]
  # TODO: find better way of removing unecessary constraints
  constraints  <- constraints[constraints$lhs %in% restParTable$mod, ]

  derivatives <- list()
  for (i in seq_len(NROW(constraints))) {
    constrVar <- constraints[i, "lhs"]
    constrEq  <- constraints[i, "rhs"]

    derivatives[[constrVar]] <- derivateConstraint(constrEq)
  }

  isLinear <- vapply(
    X = derivatives, FUN.VALUE = logical(1L),
    FUN = \(X) all(vapply(X, FUN.VALUE = logical(1L), FUN = is.atomic))
  )

  linDerivs   <- derivatives[isLinear]
  nlinDerivs  <- derivatives[!isLinear]
  nlinDerivsH <- lapply(nlinDerivs, FUN = secondDerivateConstraint)
  evalTheta   <- \(theta) c(theta, suppressWarnings(calcThetaLabel(theta, model$constrExprs))) # This could be made a bit better

  locations <- NULL
  for (g in seq_len(model$info$n.groups)) {
    submodel <- model$models[[g]]

    locations <- rbind(
       locations,
       getParamLocationsMatrices(submodel$matrices, isFree = is.na, g = g),
       getParamLocationsMatrices(submodel$labelMatrices, isFree = \(x) x != "",
                                 g = g, ignore.g.label = TRUE) # labels don't change with g here
    )
  }

  k <- nrow(locations)
  m <- length(theta)

  param.full <- locations$param
  param.part <- names(theta)

  ordering <- structure(seq_along(theta), names = param.part)
  ordering <- ordering[param.full]

  locations  <- locations[order(ordering), ]
  param.full <- locations$param

  Jacobian <- matrix(0, nrow = m, ncol = k,
                     dimnames = list(param.part, param.full))

  for (j in seq_along(param.full)) {
    g <- locations$group[[j]]
    main_idx <- model$params$SELECT_THETA_MAIN[[g]]
    label_idx <- if (length(model$params$SELECT_THETA_LAB))
      model$params$SELECT_THETA_LAB[[1L]] else integer(0L)
    candidate_idx <- c(label_idx, main_idx)
    match.part <- candidate_idx[param.part[candidate_idx] == param.full[[j]]]
    if (length(match.part))
      Jacobian[match.part[[1L]], j] <- 1
  }

  for (dep in names(linDerivs)) {
    deriv <- linDerivs[[dep]]

    for (indep in names(deriv)) {
      match.full <- param.full == dep
      match.part <- param.part == indep
      Jacobian[match.part, match.full] <- deriv[[indep]]
    }
  }

  # When a covModel is present, the A matrix is entirely determined by
  # expectedCovModel(thetaCov) rather than being free parameters in thetaMain.
  # We extend the Jacobian with those A-entry columns and fill them via central
  # finite differences on expectedCovModel — cheap (matrix algebra only,
  # no integration) and exact enough for gradient/Hessian quality.
  if (hasCovModel) {
    cov.locs <- NULL
    for (g in seq_len(model$info$n.groups)) {
      if (!is.null(model$models[[g]]$covModel$matrices))
        cov.locs <- rbind(cov.locs, getCovModelALocations(model$models[[g]], g,
                                                           method = method))
    }

    n_cov  <- NROW(cov.locs)
    cov.J  <- matrix(0, nrow = m, ncol = n_cov,
                     dimnames = list(param.part, cov.locs$param))
    eps    <- (.Machine$double.eps)^(1/4)

    for (g in seq_len(model$info$n.groups)) {
      submodel <- model$models[[g]]
      if (is.null(submodel$covModel$matrices)) next

      A.locs.g  <- cov.locs[cov.locs$group == g, , drop = FALSE]
      affecting <- c(model$params$SELECT_THETA_LAB[[1L]],
                     model$params$SELECT_THETA_COV[[g]])
      if (!length(affecting) || !NROW(A.locs.g)) next

      ri <- A.locs.g$row + 1L  # 0-indexed -> 1-indexed
      ci <- A.locs.g$col + 1L

      for (k.idx in affecting) {
        k_nm <- param.part[[k.idx]]
        theta.p <- theta.m <- theta
        theta.p[[k.idx]] <- theta.p[[k.idx]] + eps
        theta.m[[k.idx]] <- theta.m[[k.idx]] - eps

        Ap <- evalCovModelA(theta.p, submodel, model$params, g, method = method)
        Am <- evalCovModelA(theta.m, submodel, model$params, g, method = method)

        cov.J [k_nm, A.locs.g$param] <- (Ap - Am)[cbind(ri, ci)] / (2 * eps)
      }
    }

    locations <- rbind(locations, cov.locs)
    Jacobian  <- cbind(Jacobian,  cov.J)
  }

  # In multigroup models we can have duplicated labels, that doesn't work
  # with out logic, so we must add some unique identifiers to the param.full
  # We also pass param.full as is, to map back and forth.
  addid <- \(nm) paste0(nm, "#", seq_along(nm))
  colnames(Jacobian)  <- addid(colnames(Jacobian))

  locations$param <- addid(locations$param)

  list(
    param.full  = param.full,
    locations   = locations,
    Jacobian    = Jacobian,
    nlinDerivs  = nlinDerivs,
    nlinDerivsH = nlinDerivsH,
    evalTheta   = evalTheta,
    hasCovModel = hasCovModel,
    covModelMethod = method,
    useFDGradient = FALSE,
    isNonLinear = length(nlinDerivs) > 1
  )
}


derivateConstraint <- function(constr) {
  f <- stats::formula(paste0("~", constr))
  eq <- Deriv::Deriv(f, combine = "list", cache.exp = FALSE)

  vars <- all.vars(f)
  k    <- length(vars)

  if (k == 0) return(NULL)

  if (is.null(names(eq)) && k == 1L) {
    eq <- stats::setNames(list(eq), nm = vars)
  } else if (is.null(names(eq))) {
    names(eq) <- all.vars(f)
  } else {
    eq <- as.list(eq)[-1]
  }

  eq
}


# Full matrix of second derivatives of a constraint, from its first
# derivatives (as returned by derivateConstraint()): out[[a]][[b]] is the
# expression for d^2 f / (da db). Zero entries are dropped.
secondDerivateConstraint <- function(derivs) {
  out <- list()

  for (a in names(derivs)) {
    if (is.atomic(derivs[[a]])) next # constant first derivative

    for (b in names(derivs)) {
      d2 <- Deriv::Deriv(derivs[[a]], b, cache.exp = FALSE)
      if (is.numeric(d2) && all(d2 == 0)) next
      out[[a]][[b]] <- d2
    }
  }

  out
}
