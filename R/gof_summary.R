#_______________________________________________________________________________
#----                       Goodness-of-fit summary                         ----
#_______________________________________________________________________________

#' Compute the information complexity criterion (ICOMP) of Bozdogan.
#'
#' \eqn{ICOMP = -2LL + 2 C_1(\Sigma)}, where \eqn{\Sigma} is the covariance
#' matrix of the \eqn{q} estimates. \eqn{C_1(\Sigma) = q/2 \log(\lambda_a /
#' \lambda_g)} is its complexity, \eqn{\lambda_a} and \eqn{\lambda_g} being the
#' arithmetic and geometric means of its eigenvalues.
#'
#' @param minus_two_ll -2 x log-likelihood
#' @param cov covariance matrix of the estimates, `NULL` if not available
#' @return numeric value, `NA` if the covariance matrix is not available or not
#'   positive definite
#' @keywords internal
compute_icomp <- function(minus_two_ll, cov) {
  if (is.null(cov) || length(cov) == 0 || !all(is.finite(cov))) {
    return(NA_real_)
  }
  eigenvalues <- eigen(cov, symmetric = TRUE, only.values = TRUE)$values
  if (any(eigenvalues <= 0)) {
    return(NA_real_)
  }
  # The geometric mean is computed on the log scale: the product of the eigenvalues may underflow
  complexity <- length(eigenvalues) / 2 * (log(mean(eigenvalues)) - mean(log(eigenvalues)))
  return(minus_two_ll + 2 * complexity)
}

#' Compute the goodness-of-fit summary of an nlmixr2 fit.
#'
#' The objective function value of nlmixr2 omits the constant
#' \eqn{n \log(2\pi)} of the log-likelihood. As the AIC and the BIC, the ICOMP
#' is based on the full log-likelihood, so that the 3 criteria are comparable.
#'
#' @param fit nlmixr2 fit object
#' @return named list, see `inst/extdata/gof_summary.schema.json`. Metrics which
#'   are not available are `NA`.
#' @keywords internal
compute_gof_summary <- function(fit) {
  condition_number <- fit$conditionNumberCov
  return(list(
    mean_squared_error = mean((fit$DV - fit$IPRED)^2, na.rm = TRUE),
    objective_function_value = as.numeric(fit$OBJF),
    aic = as.numeric(stats::AIC(fit)),
    bic = as.numeric(stats::BIC(fit)),
    covariance_condition_number = if (is.null(condition_number)) NA_real_ else as.numeric(condition_number),
    icomp = compute_icomp(-2 * as.numeric(stats::logLik(fit)), cov = fit$cov)
  ))
}

#_______________________________________________________________________________
#----                           Result tables                               ----
#_______________________________________________________________________________

# IDs are factors in nlmixr2 fits, their original values are restored
restore_ids <- function(table) {
  table$ID <- utils::type.convert(as.character(table$ID), as.is = TRUE)
  return(table)
}

#' Get the predictions table of an nlmixr2 fit.
#'
#' @param fit nlmixr2 fit object
#' @return data frame with the columns ID, TIME, DV, PRED and IPRED, one row per
#'   observation
#' @keywords internal
get_predictions_table <- function(fit) {
  return(restore_ids(as.data.frame(fit)[, c("ID", "TIME", "DV", "PRED", "IPRED")]))
}

#' Get the ETAs table of an nlmixr2 fit.
#'
#' @param fit nlmixr2 fit object
#' @return data frame with the column ID and one column per ETA, one row per
#'   subject
#' @keywords internal
get_etas_table <- function(fit) {
  return(restore_ids(as.data.frame(fit$eta)))
}

#' Get the parameters table of an nlmixr2 fit.
#'
#' @param fit nlmixr2 fit object
#' @return `parFixedDf` data frame of nlmixr2, where the parameter names (row
#'   names, e.g. `MU_CL`) are given in a first column `Name`
#' @keywords internal
get_parameters_table <- function(fit) {
  table <- as.data.frame(fit$parFixedDf)
  return(data.frame(Name = rownames(table), table, row.names = NULL, check.names = FALSE))
}
