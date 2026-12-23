library(testthat)

test_folder <- file.path(getwd(), test_path())

warfarin_model <- function() {
  return(campsismod::read.campsis(file.path(test_folder, "models", "1cpt_fo_lag.json")))
}

warfarin_model_mu <- function() {
  return(campsismod::read.campsis(file.path(test_folder, "models", "1cpt_fo_lag_mu.json")))
}

warfarin_dataset <- function() {
  return(campsis::Dataset(json = file.path(test_folder, "datasets", "warfarin.json")))
}

# test_that("FOCEi estimation works on warfarin and the model is updated", {
#   skip_on_cran()

#   settings <- EstimationSettings(method = "focei", control = list(print = 0L))
#   results <- estimate(warfarin_model(), warfarin_dataset(), settings)
#   fit <- results@fit

#   fit_df <- fit$parFixedDf
#   fitted_model <- results@model

# })

# test_that("SAEM estimation works on warfarin and the model is updated", {
#   skip_on_cran()

#   settings <- EstimationSettings(method = "saem", control = list(nBurn = 20, nEm = 20, print = 0))
#   results <- estimate(warfarin_model_mu(), warfarin_dataset(), settings)
#   fit <- results@fit

#   fit_df <- fit$parFixedDf # Has MU_KA, MU_VC, MU_CL
#   fitted_model <- results@model # Parameters not updated

# })
