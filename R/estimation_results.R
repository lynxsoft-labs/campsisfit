#' @include estimate.R estimation_settings.R
NULL

#_______________________________________________________________________________
#----                          Estimation results                           ----
#_______________________________________________________________________________

#' Estimation results.
#'
#' Object returned by [estimate()].
#'
#' @param model Campsis model, with the estimated parameter values
#' @param settings estimation settings, see [EstimationSettings()]
#' @param fit nlmixr2 fit object
#' @return an `EstimationResults` S7 object
#' @export
EstimationResults <- S7::new_class(
  name = "EstimationResults",
  package = "campsisfit",
  properties = list(
    model = S7::new_property(campsis_model_class, default = quote(campsismod::CampsisModel())),
    settings = EstimationSettings,
    fit = S7::class_any
  )
)

S7::method(print, EstimationResults) <- function(x, ...) {
  cat("Estimation method:", x@settings@method, "\n")
  objf <- x@fit$objf
  if (!is.null(objf)) {
    cat("Objective function value:", format(objf, nsmall = 3), "\n")
  }
  cat("\n")
  methods::show(x@model@parameters)
  return(invisible(x))
}

#' Convert an estimated (co)variance into the type of an OMEGA.
#'
#' Inverse of [campsismod::standardise()]: variances are converted to
#' `var`, `sd`, `cv` or `cv%`, covariances to `covar` or `cor`.
#'
#' @param omega OMEGA parameter
#' @param matrix estimated OMEGA matrix, with ETA names
#' @param eta1 name of the first ETA
#' @param eta2 name of the second ETA
#' @return numeric value
#' @keywords internal
omega_value <- function(omega, matrix, eta1, eta2) {
  if (eta1 == eta2) {
    var <- matrix[eta1, eta1]
    return(switch(
      omega@type,
      var = var,
      sd = sqrt(var),
      cv = sqrt(exp(var) - 1),
      "cv%" = 100 * sqrt(exp(var) - 1),
      stop(sprintf("Unsupported OMEGA type '%s' for %s", omega@type, eta1))
    ))
  }
  covar <- matrix[eta1, eta2]
  return(switch(
    omega@type,
    covar = covar,
    cor = covar / sqrt(matrix[eta1, eta1] * matrix[eta2, eta2]),
    stop(sprintf("Unsupported OMEGA type '%s' for %s/%s", omega@type, eta1, eta2))
  ))
}

#' Transform the THETA estimates back to the scale of the Campsis model.
#'
#' Mu-referenced THETAs are estimated on the log scale under the name of their
#' mu-reference (e.g. `MU_CL`). They are exponentiated and renamed after their
#' THETA (e.g. `THETA_CL`). Other THETAs are returned as is.
#'
#' @param theta named vector of THETA estimates, as returned by nlmixr2
#' @param mu_refs mu-referenced THETAs, see [nlmixr_mu_references()]
#' @return named vector of THETA estimates, on the natural scale
#' @keywords internal
back_transform_theta <- function(theta, mu_refs) {
  for (ref in mu_refs) {
    index <- match(ref$mu, names(theta))
    if (!is.na(index)) {
      theta[[index]] <- exp(theta[[index]])
      names(theta)[index] <- ref$theta
    }
  }
  return(theta)
}

#' Transform the covariance matrix of the THETA estimates back to the scale of
#' the Campsis model.
#'
#' The delta method is used: \eqn{V = J \Sigma J^T}, where \eqn{\Sigma} is the
#' covariance matrix of the estimates and \eqn{J} the Jacobian of the
#' back-transformation. Since each THETA is transformed on its own, \eqn{J} is
#' diagonal: its elements are \eqn{exp(MU_X)} for mu-referenced THETAs
#' (\eqn{THETA_X = exp(MU_X)}) and 1 for the others.
#'
#' @param cov covariance matrix of the estimates, as returned by nlmixr2
#' @param theta named vector of THETA estimates, as returned by nlmixr2
#' @param mu_refs mu-referenced THETAs, see [nlmixr_mu_references()]
#' @return covariance matrix of the THETAs on the natural scale. Rows and
#'   columns of the other parameters (e.g. OMEGAs) are discarded.
#' @keywords internal
back_transform_theta_cov <- function(cov, theta, mu_refs) {
  estimated <- intersect(colnames(cov), names(theta))
  cov <- cov[estimated, estimated, drop = FALSE]
  theta <- theta[estimated]
  mu_names <- vapply(mu_refs, function(ref) ref$mu, character(1))
  jacobian <- ifelse(estimated %in% mu_names, exp(theta), 1)
  cov <- cov * outer(jacobian, jacobian)
  theta_names <- names(back_transform_theta(theta, mu_refs))
  dimnames(cov) <- list(theta_names, theta_names)
  return(cov)
}

#' Update the parameters of a Campsis model with estimated values.
#'
#' THETAs are matched by name (e.g. `THETA_CL`) and OMEGAs by ETA names (e.g.
#' `ETA_CL`). Mu-referenced THETAs, estimated on the log scale (e.g. `MU_CL`),
#' are transformed back to the natural scale. OMEGAs keep their type (e.g.
#' `cv%`). Fixed THETAs, parameters absent from the estimates (e.g. not used in
#' the model code) and SIGMAs are left unchanged.
#'
#' The variance-covariance matrix of the model is replaced by the one of the
#' estimated THETAs, on the natural scale (see [back_transform_theta_cov()]).
#' The uncertainty on the OMEGAs is not kept. Without covariance matrix, the
#' matrix of the model is emptied, since it does not apply to the new estimates.
#'
#' @param model Campsis model, as exported to nlmixr2
#' @param theta named vector of THETA estimates, as returned by nlmixr2
#' @param omega estimated OMEGA matrix, with ETA names
#' @param cov covariance matrix of the estimates, as returned by nlmixr2, `NULL`
#'   if not available
#' @return the updated Campsis model
#' @keywords internal
update_model_parameters <- function(model, theta, omega, cov = NULL) {
  mu_refs <- nlmixr_mu_references(model)
  natural_theta <- back_transform_theta(theta, mu_refs)
  parameters <- model@parameters
  is_diag_omega <- vapply(
    parameters@list,
    function(p) methods::is(p, "omega") && campsismod::is_diag(p),
    logical(1)
  )
  diag_omegas <- parameters@list[is_diag_omega]
  eta_names <- vapply(diag_omegas, campsismod::get_name_in_model, character(1))
  eta_indexes <- vapply(diag_omegas, function(p) p@index, integer(1))
  estimated_etas <- rownames(omega)

  parameters@list <- lapply(parameters@list, function(p) {
    if (methods::is(p, "theta")) {
      name <- campsismod::get_name_in_model(p)
      if (name %in% names(natural_theta) && !isTRUE(p@fix)) {
        p@value <- natural_theta[[name]]
      }
    } else if (methods::is(p, "omega")) {
      eta1 <- eta_names[match(p@index, eta_indexes)]
      eta2 <- eta_names[match(p@index2, eta_indexes)]
      if (all(c(eta1, eta2) %in% estimated_etas)) {
        p@value <- omega_value(p, matrix = omega, eta1 = eta1, eta2 = eta2)
      }
    }
    return(p)
  })
  parameters@varcov <- if (is.null(cov)) {
    matrix(numeric(0), nrow = 0, ncol = 0)
  } else {
    back_transform_theta_cov(cov, theta = theta, mu_refs = mu_refs)
  }
  model@parameters <- parameters
  return(model)
}

#' Write estimation results to a folder.
#'
#' The folder is created if it does not exist. It receives the following files:
#' * `model.campsis`: the Campsis model with the estimated parameters (JSON v2.0)
#' * `predictions.csv`: observations and predictions (columns ID, TIME, DV, PRED
#'   and IPRED)
#' * `etas.csv`: individual ETAs (column ID and one column per ETA)
#' * `parameters.csv`: parameter estimates, as reported by nlmixr2 (`parFixedDf`),
#'   with the parameter names in column `Name`
#' * `gof_summary.json`: goodness-of-fit summary (mean squared error, objective
#'   function value, AIC, BIC, condition number of the covariance matrix and
#'   ICOMP), described by the JSON schema `inst/extdata/gof_summary.schema.json`
#' * `settings.json`: the estimation settings, see [write_settings()]
#' * `fit.rds`: the nlmixr2 fit object, to be read with [readRDS()]
#'
#' Since `model.campsis` is a JSON file without `.json` extension, it is read back
#' with [campsismod::load_from_json()] (see examples), not
#' [campsismod::read.campsis()].
#'
#' @param results an [EstimationResults()] object
#' @param folder path to the output folder
#' @return the folder path, invisibly
#' @export
#' @examplesIf interactive() && requireNamespace("nlmixr2data", quietly = TRUE)
#' file <- system.file("extdata", "theo_sd_model.json", package = "campsisfit")
#' model <- campsismod::read.campsis(file)
#' results <- estimate(model, nlmixr2data::theo_sd, EstimationSettings(method = "focei"))
#' folder <- file.path(tempdir(), "theo_sd_focei")
#' write_results(results, folder)
#' json <- paste0(readLines(file.path(folder, "model.campsis")), collapse = "\n")
#' campsismod::load_from_json(campsismod::CampsisModel(), json)
write_results <- function(results, folder) {
  if (!S7::S7_inherits(results, EstimationResults)) {
    stop("Argument results must be an EstimationResults object")
  }
  if (!is.character(folder) || length(folder) != 1 || is.na(folder) || folder == "") {
    stop("Argument folder must be a single, non-empty path")
  }
  if (file.exists(folder) && !dir.exists(folder)) {
    stop(sprintf("'%s' is a file, not a folder", folder))
  }
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  fit <- results@fit

  # The model is converted to JSON beforehand: write() only does it for files with a .json extension
  campsismod::export_to_json(results@model, version = "2.0") |>
    campsismod::write(file = file.path(folder, "model.campsis"))
  write_table(get_predictions_table(fit), file = file.path(folder, "predictions.csv"))
  write_table(get_etas_table(fit), file = file.path(folder, "etas.csv"))
  write_table(get_parameters_table(fit), file = file.path(folder, "parameters.csv"))
  writeLines(gof_summary_to_json(compute_gof_summary(fit)), con = file.path(folder, "gof_summary.json"))
  write_settings(results@settings, file = file.path(folder, "settings.json"))
  saveRDS(fit, file = file.path(folder, "fit.rds"))
  return(invisible(folder))
}

write_table <- function(table, file) {
  utils::write.csv(table, file = file, row.names = FALSE, na = "")
}
