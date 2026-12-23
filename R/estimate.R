#_______________________________________________________________________________
#----                              estimate                                 ----
#_______________________________________________________________________________

# S4 class from campsismod, used for S7 dispatch
campsis_model_class <- methods::getClass("campsis_model", where = asNamespace("campsismod"))

#' Estimate the parameters of a model.
#'
#' The Campsis model is exported to nlmixr2 and fitted on the dataset with the
#' method and control options given in the settings. The estimated THETAs and
#' OMEGAs are written back into the Campsis model, on their original scale.
#'
#' The variance-covariance matrix of the THETA estimates, if available, is
#' stored in the Campsis model as well. For mu-referenced THETAs, estimated on
#' the log scale, it is translated to the natural scale with the delta method.
#' The uncertainty on the OMEGAs is not kept.
#'
#' @param model Campsis model
#' @param dataset Campsis dataset (see [campsis::Dataset()]), or data frame or
#'   tibble in the nlmixr2 data format (columns ID, TIME, DV, AMT, EVID, CMT,
#'   etc.). A Campsis dataset is converted with `campsis_dataset_to_tibble()`.
#' @param settings estimation settings, see [EstimationSettings()]
#' @param ... extra arguments, not used
#' @return an [EstimationResults()] object, holding the Campsis model with the
#'   estimated parameters (`@model`), the settings (`@settings`) and the
#'   nlmixr2 fit (`@fit`)
#' @export
#' @examplesIf interactive() && requireNamespace("nlmixr2data", quietly = TRUE)
#' file <- system.file("extdata", "theo_sd_model.json", package = "campsisfit")
#' model <- campsismod::read.campsis(file)
#' results <- estimate(model, nlmixr2data::theo_sd, EstimationSettings(method = "focei"))
#' results
#' results@model
estimate <- S7::new_generic(
  "estimate",
  dispatch_args = "model",
  function(model, dataset, settings = EstimationSettings(), ...) {
    S7::S7_dispatch()
  }
)

S7::method(estimate, campsis_model_class) <- function(model, dataset, settings = EstimationSettings(), ...) {
  if (is_campsis_dataset(dataset)) {
    dataset <- campsis_dataset_to_tibble(dataset, model)
  }
  if (!is.data.frame(dataset)) {
    stop("Argument dataset must be a Campsis dataset or a data frame")
  }
  if (!S7::S7_inherits(settings, EstimationSettings)) {
    stop("Argument settings must be an EstimationSettings object")
  }
  if (length(get_endpoints(model)) == 0) {
    stop("The model has no endpoint: a residual error model is required for estimation")
  }
  fit <- nlmixr2est::nlmixr2(
    object = nlmixr_function(model),
    data = dataset,
    est = settings@method,
    control = settings@control
  )
  return(EstimationResults(
    model = update_model_parameters(model, theta = fit$theta, omega = fit$omega, cov = fit$cov),
    settings = settings,
    fit = fit
  ))
}

is_campsis_dataset <- function(x) {
  return(methods::is(x, "dataset"))
}

#' Convert a Campsis dataset to a tibble in the nlmixr2 data format.
#'
#' The dataset is exported to rxode2 with the model. Since the estimation
#' algorithm samples the ETAs itself, all OMEGAs are discarded from the model
#' beforehand, so that no ETAs are generated in the exported dataset.
#'
#' @param dataset Campsis dataset
#' @param model Campsis model
#' @return a tibble
#' @export
campsis_dataset_to_tibble <- function(dataset, model) {
  model@parameters@list <- model@parameters@list |> purrr::discard(~ is(.x, "omega"))
  return(campsismod::export(dataset, dest = "rxode2", model = model))
}

#' Get the nlmixr2 model function of a Campsis model.
#'
#' @param model Campsis model
#' @return a function with `ini()` and `model()` blocks, understood by nlmixr2
#' @keywords internal
nlmixr_function <- function(model) {
  code <- campsismod::export(model, dest = "nlmixr2") |>
    campsismod::to_string()
  return(eval(parse(text = code), envir = globalenv()))
}
