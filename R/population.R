#' Practical identifiability of a population design
#'
#' Computes the expected population Fisher information matrix for `n`
#' individuals with the same design, under a nonlinear mixed-effects model
#' with log-normal between-subject variability (BSV):
#' `theta_i = theta * exp(eta_i)`, `eta_i ~ N(0, Omega)`, `Omega` diagonal.
#' The result gives the expected relative standard error (RSE) of the fixed
#' effects, of the BSV variances `omega^2` and, by default, of the residual
#' variances, so that one can see before a study whether its design can
#' determine the variability of each parameter.
#'
#' The information is that of the first-order (FO) linearisation of the model
#' around `eta = 0` (Mentré, Mallet and Baccar 1997; Retout and Mentré 2003).
#' For each individual the observations are approximately normal with mean
#' `f(theta)` and variance `V = F Omega F' + Sigma`, where `F` holds the
#' sensitivities of the predictions to `eta` and `Sigma` the residual
#' variances. The block-diagonal ("reduced") form is used: the information on
#' the fixed effects is `J' V^-1 J`, and that on the variances is
#' `tr(V^-1 dV_a V^-1 dV_b) / 2`; the dependence of `V` on the fixed effects
#' is ignored, as in the default of PopED, because it predicts the precision
#' of FOCE estimates better than the full FO form (Nyberg et al. 2012).
#'
#' With exponential residual error the model is linearised on the log scale.
#' Residual variances are named `sigma2_add(y)`, `sigma2_prop(y)` and
#' `sigma2_exp(y)` for output `y`, and BSV variances `omega2(p)`.
#'
#' Statuses are those of [practical_identifiability()]. A variance that is
#' `non_identifiable` cannot be separated, for this design, from the other
#' variances (for example BSV on a parameter that does not affect the sampled
#' outputs, or two BSVs that the design confounds). The FO approximation is
#' local and becomes inaccurate for large BSV or strongly nonlinear models;
#' see `validation/population-fim.md` for its comparison with repeated FOCEi
#' estimation.
#'
#' @inheritParams practical_identifiability
#' @param omega Named numeric vector of BSV variances (`omega^2`, the variance
#'   of `eta` on the log scale) for the parameters with variability, for
#'   example `c(CL = 0.09, V = 0.09)` (30% coefficient of variation).
#' @param n Number of individuals with the same design.
#' @param estimate_error If `TRUE` (default), the residual variances are
#'   estimated together with the other parameters, as in a population
#'   analysis; if `FALSE` they are treated as known.
#' @return An object of class `pkident_population` (also a
#'   `pkident_practical`). Use [as_table()] with `"parameters"`,
#'   `"directions"` or `"correlation"`.
#' @references
#' Mentré F, Mallet A, Baccar D (1997). Optimal design in random-effects
#' regression models. Biometrika 84, 429-442.
#'
#' Retout S, Mentré F (2003). Further developments of the Fisher information
#' matrix in nonlinear mixed effects models with evaluation in population
#' pharmacokinetics. Journal of Biopharmaceutical Statistics 13, 209-227.
#'
#' Nyberg J, Ueckert S, Strömberg EA, Hennig S, Karlsson MO, Hooker AC (2012).
#' PopED: an extended, parallelized, nonlinear mixed effects models optimal
#' design tool. Computer Methods and Programs in Biomedicine 108, 789-805.
#' @examples
#' m <- reference_model("A3")
#' pop <- population_identifiability(
#'   m,
#'   design = c(0.5, 1, 2, 4, 8, 12, 24),
#'   values = c(ka = 1, CL = 2, V = 20, DOSE = 100),
#'   omega = c(CL = 0.09, V = 0.09, ka = 0.09),
#'   error = residual_error(add = 0.05, prop = 0.1),
#'   n = 50
#' )
#' pop
#' @export
population_identifiability <- function(m, design, values, omega, error = residual_error(prop = 0.1), inputs = list(),
                                       n = 50, events = NULL, estimate_error = TRUE, rse_limit = 30,
                                       rtol = 1e-10, atol = 1e-12) {
  if (!inherits(m, "pkident_model")) pki_abort("PKI009", "`m` must be a pkident_model from pkpd_model().")
  started <- Sys.time()
  if (!is.numeric(n) || length(n) != 1L || n <= 0) pki_abort("PKI009", "`n` must be a positive number.")
  if (!is.logical(estimate_error) || length(estimate_error) != 1L || is.na(estimate_error)) {
    pki_abort("PKI009", "`estimate_error` must be TRUE or FALSE.")
  }
  values <- check_values(m, values)
  if (!is.numeric(omega) || !length(omega) || is.null(names(omega)) || anyDuplicated(names(omega)) ||
      any(!is.finite(omega)) || any(omega <= 0)) {
    pki_abort("PKI009", "`omega` must be a named vector of positive BSV variances.")
  }
  bad <- setdiff(names(omega), m$parameters)
  if (length(bad)) {
    pki_abort("PKI009", sprintf("`omega` names must be unknown parameters of the model; not: %s.", paste(bad, collapse = ", ")))
  }
  fi <- population_fim(m, design, values, omega, error, inputs, events, estimate_error, rtol, atol)
  sm <- summarise_fim(n * fi$fim, fi$values, rse_limit)
  structure(
    list(
      parameters = sm$parameters,
      directions = sm$directions,
      correlation = sm$correlation,
      fim = n * fi$fim,
      fim_log = sm$fim_log,
      condition_number = sm$condition_number,
      n_observations = fi$n_observations,
      design = fi$design,
      values = values,
      omega = omega,
      error = fi$error,
      settings = list(n = n, rse_limit = rse_limit, rtol = rtol, atol = atol, events = !is.null(events),
                      estimate_error = estimate_error, approximation = "FO, block-diagonal"),
      model = m,
      versions = list(pkident = as.character(utils::packageVersion("pkident")),
                      rxode2 = m$source$rxode2_version, symengine = m$source$symengine_version),
      elapsed_seconds = as.numeric(difftime(Sys.time(), started, units = "secs"))
    ),
    class = c("pkident_population", "pkident_practical")
  )
}

# FO block-diagonal population information of one individual. Returns the
# matrix and the values of all population parameters (fixed effects, BSV
# variances, residual variances) on the natural scale.
population_fim <- function(m, design, values, omega, error, inputs, events, estimate_error, rtol, atol) {
  ds <- design_solution(m, design, values, error, inputs, events, rtol, atol)
  theta <- m$parameters
  th <- values[theta]
  E <- J <- Fe <- NULL
  r <- numeric(0)
  dsig <- list()
  sig_values <- numeric(0)
  for (o in names(ds$design)) {
    idx <- match(ds$design[[o]], ds$times)
    f <- ds$sol[[o]]$y[idx]
    S <- ds$sol[[o]]$S[idx, , drop = FALSE]
    colnames(S) <- theta
    e <- ds$error[[o]]
    if (e$exp > 0) {
      if (any(f <= 0)) pki_abort("PKI009", sprintf("Exponential error needs positive predictions of `%s`.", o))
      S <- S / f
      ro <- rep(e$exp^2, length(f))
      comp <- list(exp = rep(1, length(f)))
      sv <- c(exp = e$exp^2)
    } else {
      ro <- e$add^2 + (e$prop * f)^2
      if (any(ro <= 0)) {
        pki_abort("PKI009", sprintf("The residual variance of `%s` is zero at some sampling times; add an additive component.", o))
      }
      comp <- list(add = rep(1, length(f)), prop = f^2)
      sv <- c(add = e$add^2, prop = e$prop^2)
      keep <- sv > 0
      comp <- comp[keep]
      sv <- sv[keep]
    }
    offset <- length(r)
    for (k in names(sv)) {
      nm <- sprintf("sigma2_%s(%s)", k, o)
      dsig[[nm]] <- list(rows = offset + seq_along(f), diag = comp[[k]])
      sig_values[nm] <- sv[[k]]
    }
    J <- rbind(J, S)
    Fe <- rbind(Fe, sweep(S[, names(omega), drop = FALSE], 2, th[names(omega)], `*`))
    r <- c(r, ro)
  }
  nobs <- length(r)
  V <- Fe %*% (omega * t(Fe)) + diag(r, nobs)
  Vi <- solve(V)
  fim_fixed <- crossprod(J, Vi %*% J)
  dimnames(fim_fixed) <- list(theta, theta)

  # Variance block: 0.5 tr(Vi dVa Vi dVb), with dV for omega2_k = F_k F_k'
  # and for a residual variance a diagonal matrix on the rows of its output.
  dV <- lapply(names(omega), function(k) tcrossprod(Fe[, k]))
  names(dV) <- sprintf("omega2(%s)", names(omega))
  var_values <- stats::setNames(unname(omega), names(dV))
  if (estimate_error) {
    for (nm in names(dsig)) {
      d <- numeric(nobs)
      d[dsig[[nm]]$rows] <- dsig[[nm]]$diag
      dV[[nm]] <- diag(d, nobs)
    }
    var_values <- c(var_values, sig_values)
  }
  A <- lapply(dV, function(D) Vi %*% D)
  nv <- length(A)
  fim_var <- matrix(0, nv, nv, dimnames = list(names(A), names(A)))
  for (a in seq_len(nv)) for (b in a:nv) {
    fim_var[a, b] <- fim_var[b, a] <- 0.5 * sum(A[[a]] * t(A[[b]]))
  }
  all_names <- c(theta, names(A))
  fim <- matrix(0, length(all_names), length(all_names), dimnames = list(all_names, all_names))
  fim[theta, theta] <- fim_fixed
  fim[names(A), names(A)] <- fim_var
  list(fim = fim, values = c(th, var_values), n_observations = nobs, design = ds$design, error = ds$error)
}

#' @export
print.pkident_population <- function(x, ...) {
  cat("<pkident population practical identifiability>\n")
  cat(sprintf("Expected population Fisher information (FO, block-diagonal) for %s individuals, %d observations each; LOCAL approximation.\n",
              format(x$settings$n), x$n_observations))
  cat(sprintf("Residual variances %s.\n", if (x$settings$estimate_error) "estimated" else "known"))
  cat(sprintf("Condition number (log scale): %s\n", if (is.finite(x$condition_number)) format(signif(x$condition_number, 3)) else "Inf (singular)"))
  p <- x$parameters
  for (i in seq_len(nrow(p))) {
    cat(sprintf("  %-18s RSE %8s%%  %s\n", p$parameter[i],
                if (is.finite(p$rse_percent[i])) formatC(p$rse_percent[i], format = "f", digits = 1) else "Inf",
                p$status[i]))
  }
  if (any(p$status == "unresolved")) {
    cat("Note: some RSEs exceed ", x$settings$rse_limit, "%; the linear approximation is unreliable for them.\n", sep = "")
  }
  invisible(x)
}
