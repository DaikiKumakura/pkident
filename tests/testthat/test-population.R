tt <- c(0.25, 0.5, 1, 2, 4, 8, 12, 24)
vals_a1 <- c(CL = 2, V = 20, DOSE = 100)

# Closed-form FO block-diagonal population information for one-compartment
# IV bolus with log-normal BSV on CL and V and combined residual error.
analytic_pop_fim_a1 <- function(om, add, prop, estimate_error = TRUE) {
  y <- 100 / 20 * exp(-2 / 20 * tt)
  J <- cbind(CL = -tt / 20 * y, V = y * (-1 / 20 + 2 * tt / 400))
  Fe <- cbind(CL = J[, "CL"] * 2, V = J[, "V"] * 20)
  V <- Fe %*% diag(om) %*% t(Fe) + diag(add^2 + prop^2 * y^2)
  Vi <- solve(V)
  dV <- list(tcrossprod(Fe[, 1]), tcrossprod(Fe[, 2]))
  if (estimate_error) dV <- c(dV, list(diag(length(tt)), diag(y^2)))
  B <- outer(seq_along(dV), seq_along(dV), Vectorize(function(a, b) 0.5 * sum(diag(Vi %*% dV[[a]] %*% Vi %*% dV[[b]]))))
  out <- matrix(0, 2 + length(dV), 2 + length(dV))
  out[1:2, 1:2] <- t(J) %*% Vi %*% J
  out[-(1:2), -(1:2)] <- B
  out
}

test_that("the population information agrees with the closed-form FO result", {
  om <- c(CL = 0.09, V = 0.04)
  e <- residual_error(add = 0.05, prop = 0.1)
  p <- population_identifiability(reference_model("A1"), tt, vals_a1, om, e, n = 1)
  expect_identical(p$parameters$parameter,
                   c("CL", "V", "omega2(CL)", "omega2(V)", "sigma2_add(cp)", "sigma2_prop(cp)"))
  expect_equal(unname(p$fim), analytic_pop_fim_a1(om, 0.05, 0.1), tolerance = 1e-7)
  pk <- population_identifiability(reference_model("A1"), tt, vals_a1, om, e, n = 1, estimate_error = FALSE)
  expect_equal(unname(pk$fim), analytic_pop_fim_a1(om, 0.05, 0.1, FALSE), tolerance = 1e-7)
})

test_that("population RSEs scale with the number of individuals", {
  om <- c(CL = 0.09, V = 0.09)
  p1 <- population_identifiability(reference_model("A1"), tt, vals_a1, om, n = 10)
  p4 <- population_identifiability(reference_model("A1"), tt, vals_a1, om, n = 40)
  expect_equal(p4$parameters$rse_percent, p1$parameters$rse_percent / 2, tolerance = 1e-10)
})

test_that("without BSV information the fixed effects match the individual result", {
  e <- residual_error(add = 0.05)
  p <- population_identifiability(reference_model("A1"), tt, vals_a1, c(CL = 1e-12), e, n = 1, estimate_error = FALSE)
  ind <- practical_identifiability(reference_model("A1"), tt, vals_a1, e)
  expect_equal(unname(p$fim[1:2, 1:2]), unname(ind$fim), tolerance = 1e-6)
})

test_that("BSV that the design cannot separate is non-identifiable", {
  # One sample: BSV of CL and V and the residual variance are confounded.
  p <- population_identifiability(reference_model("A1"), 2, vals_a1, c(CL = 0.09, V = 0.09),
                                  residual_error(add = 0.05), n = 100)
  st <- stats::setNames(p$parameters$status, p$parameters$parameter)
  expect_true(all(st[c("omega2(CL)", "omega2(V)", "sigma2_add(cp)")] == "non_identifiable"))
  # A structurally non-identifiable fixed effect stays non-identifiable.
  p2 <- population_identifiability(reference_model("A2"), tt, c(ka = 1, CL = 2, V = 20, F = 0.7, DOSE = 100),
                                   c(CL = 0.09), n = 50)
  expect_identical(p2$parameters$status[p2$parameters$parameter == "F"], "non_identifiable")
})

test_that("exponential error is linearised on the log scale", {
  e <- residual_error(exp = 0.1)
  p <- population_identifiability(reference_model("A1"), tt, vals_a1, c(CL = 0.09), e, n = 1)
  # log f = log(DOSE/V) - CL t / V: dlogf/deta_CL = -CL t / V, independent of f
  Fe <- -2 * tt / 20
  V <- 0.09 * tcrossprod(Fe) + diag(0.01, length(tt))
  expect_equal(p$fim["omega2(CL)", "omega2(CL)"], 0.5 * sum(diag(solve(V, tcrossprod(Fe)) %*% solve(V, tcrossprod(Fe)))),
               tolerance = 1e-7)
  expect_identical(p$parameters$parameter[4], "sigma2_exp(cp)")
})

test_that("invalid omega is rejected", {
  m <- reference_model("A1")
  expect_error(population_identifiability(m, tt, vals_a1, c(Q = 0.1)), class = "pkident_PKI009")
  expect_error(population_identifiability(m, tt, vals_a1, c(CL = -1)), class = "pkident_PKI009")
  expect_error(population_identifiability(m, tt, vals_a1, 0.1), class = "pkident_PKI009")
})
