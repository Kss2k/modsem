devtools::load_all()

m1 <- '
  X =~ x1 + x2 + x3
  Z =~ z1 + z2 + z3
  Y =~ y1 + y2 + y3
  Y ~ X + Z + X:Z
'

set.seed(2938)
data <- oneInt
data$cluster <- sample(1:100, nrow(data), replace = TRUE)

strip <- function(x) matrix(as.numeric(x), nrow = NROW(x))

sandwich <- function(fit) {
  invH <- solve(strip(modsem_inspect(fit, "information.hessian")))
  invH %*% strip(modsem_inspect(fit, "information")) %*% invH
}

for (method in c("lms", "qml")) {
  for (cluster in list(NULL, "cluster")) {
    fit <- modsem(m1, data = data, method = method, robust.se = TRUE,
                  OFIM.hessian = FALSE, cluster = cluster)

    H   <- modsem_inspect(fit, "information.hessian")
    OPG <- modsem_inspect(fit, "information.opg")

    testthat::expect_true(is.matrix(H))
    testthat::expect_equal(dimnames(H), dimnames(fit$vcov.free))
    testthat::expect_equal(strip(OPG), strip(fit$FIM))
    testthat::expect_equal(strip(modsem_inspect(fit, "hessian")), -strip(H))
    testthat::expect_equal(strip(fit$vcov.free), strip(sandwich(fit)),
                           tolerance = 1e-6)
  }

  # non-robust, hessian based
  fit <- modsem(m1, data = oneInt, method = method, OFIM.hessian = TRUE)
  testthat::expect_equal(strip(modsem_inspect(fit, "information.hessian")),
                         strip(fit$FIM))
  testthat::expect_null(modsem_inspect(fit, "information.opg"))
  testthat::expect_equal(strip(fit$vcov.free), strip(solve(fit$FIM)),
                         tolerance = 1e-6)

  # non-robust, OPG based
  fit <- modsem(m1, data = oneInt, method = method, OFIM.hessian = FALSE)
  testthat::expect_null(modsem_inspect(fit, "information.hessian"))
  testthat::expect_null(modsem_inspect(fit, "hessian"))
  testthat::expect_equal(strip(modsem_inspect(fit, "information.opg")),
                         strip(fit$FIM))

  # expected information
  fit <- modsem(m1, data = oneInt, method = method, FIM = "expected",
                robust.se = TRUE)
  testthat::expect_null(modsem_inspect(fit, "information.hessian"))
  testthat::expect_equal(strip(modsem_inspect(fit, "information.opg")),
                         strip(fit$FIM))

  # no warnings for missing (NULL) fields in default
  testthat::expect_no_warning(modsem_inspect(fit))
}
