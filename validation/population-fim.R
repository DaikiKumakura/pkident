# Validation of population_identifiability() (FO block-diagonal population
# Fisher information).
#
# For each scenario, population data sets are simulated at the true values
# (log-normal BSV, combined residual error) and fitted by FOCEi in nlmixr2
# with all fixed effects, BSV variances and residual SDs estimated. The
# expected RSEs are compared with the spread of the estimates: for fixed
# effects the SD of the log estimates, for variances the SD of the estimates
# divided by the true value. Run from the package root:
#   Rscript validation/population-fim.R [reps]
# Results are written to validation/population-fim-results.csv and the raw
# estimates to validation/population-fim-estimates.csv.

suppressMessages(devtools::load_all(".", quiet = TRUE))
suppressMessages(library(nlmixr2est))

args <- commandArgs(trailingOnly = TRUE)
reps <- if (length(args)) as.integer(args[1]) else 200L

tt <- c(0.25, 0.5, 1, 2, 4, 8, 12, 24)
scenarios <- list(
  list(id = "A3_n50", label = "One-compartment oral, 50 individuals, BSV 30% on CL, V, ka",
       n = 50, omega = c(CL = 0.09, V = 0.09, ka = 0.09)),
  list(id = "A3_n20", label = "Same with 20 individuals",
       n = 20, omega = c(CL = 0.09, V = 0.09, ka = 0.09))
)
values <- c(ka = 1, CL = 2, V = 20, DOSE = 100)
add <- 0.05
prop <- 0.1

fit_model <- function() {
  ini({
    tka <- log(1); tcl <- log(2); tv <- log(20)
    eta.ka ~ 0.09; eta.cl ~ 0.09; eta.v ~ 0.09
    add.sd <- 0.05; prop.sd <- 0.1
  })
  model({
    ka <- exp(tka + eta.ka); CL <- exp(tcl + eta.cl); V <- exp(tv + eta.v)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - CL / V * central
    cp <- central / V
    cp ~ add(add.sd) + prop(prop.sd) + combined2()
  })
}

simulate_data <- function(n, omega, seed) {
  set.seed(seed)
  eta <- sapply(c("ka", "CL", "V"), function(p) stats::rnorm(n, 0, sqrt(omega[[p]])))
  do.call(rbind, lapply(seq_len(n), function(i) {
    ka <- values[["ka"]] * exp(eta[i, "ka"]); CL <- values[["CL"]] * exp(eta[i, "CL"]); V <- values[["V"]] * exp(eta[i, "V"])
    k <- CL / V
    f <- values[["DOSE"]] / V * ka / (ka - k) * (exp(-k * tt) - exp(-ka * tt))
    y <- f + stats::rnorm(length(tt), 0, sqrt(add^2 + (prop * f)^2))
    rbind(data.frame(ID = i, TIME = 0, DV = NA, AMT = values[["DOSE"]], EVID = 1, CMT = "depot"),
          data.frame(ID = i, TIME = tt, DV = y, AMT = 0, EVID = 0, CMT = "central"))
  }))
}

results <- list()
estimates <- list()
for (sc in scenarios) {
  pop <- population_identifiability(reference_model("A3"), tt, values, sc$omega,
                                    residual_error(add = add, prop = prop), n = sc$n)
  est <- list()
  for (r in seq_len(reps)) {
    d <- simulate_data(sc$n, sc$omega, seed = 1000 + r)
    fit <- tryCatch(suppressWarnings(suppressMessages(nlmixr2(fit_model, d, est = "focei",
                                                              control = foceiControl(print = 0, covMethod = "")))),
                    error = function(e) NULL)
    if (is.null(fit)) next
    fe <- fit$theta
    om <- diag(fit$omega)
    est[[length(est) + 1]] <- data.frame(scenario = sc$id, rep = r,
                                         CL = exp(fe[["tcl"]]), V = exp(fe[["tv"]]), ka = exp(fe[["tka"]]),
                                         `omega2(CL)` = om[["eta.cl"]], `omega2(V)` = om[["eta.v"]], `omega2(ka)` = om[["eta.ka"]],
                                         `sigma2_add(cp)` = fe[["add.sd"]]^2, `sigma2_prop(cp)` = fe[["prop.sd"]]^2,
                                         check.names = FALSE)
    if (r %% 20 == 0) message(sc$id, ": ", r, " of ", reps)
  }
  est <- do.call(rbind, est)
  estimates[[sc$id]] <- est
  p <- pop$parameters
  emp <- vapply(p$parameter, function(nm) {
    x <- est[[nm]]
    if (nm %in% c("CL", "V", "ka")) 100 * stats::sd(log(x)) else 100 * stats::sd(x) / p$value[p$parameter == nm]
  }, numeric(1))
  bias <- vapply(p$parameter, function(nm) 100 * (mean(est[[nm]]) / p$value[p$parameter == nm] - 1), numeric(1))
  results[[sc$id]] <- data.frame(scenario = sc$id, label = sc$label, n = sc$n, parameter = p$parameter,
                                 expected_rse = round(p$rse_percent, 2), empirical_rse = round(emp, 2),
                                 ratio = round(emp / p$rse_percent, 3), mean_bias_percent = round(bias, 2),
                                 converged = nrow(est), reps = reps)
}
res <- do.call(rbind, results)
utils::write.csv(res, "validation/population-fim-results.csv", row.names = FALSE)
utils::write.csv(do.call(rbind, estimates), "validation/population-fim-estimates.csv", row.names = FALSE)
print(res[, c("scenario", "parameter", "expected_rse", "empirical_rse", "ratio", "mean_bias_percent", "converged")])
cat("Versions: pkident", as.character(utils::packageVersion("pkident")),
    "nlmixr2est", as.character(utils::packageVersion("nlmixr2est")),
    "rxode2", as.character(utils::packageVersion("rxode2")), "\n")
