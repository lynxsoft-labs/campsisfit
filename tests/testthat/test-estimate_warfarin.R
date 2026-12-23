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

quietly <- function(expr) {
  return(suppressMessages(suppressWarnings(expr)))
}

thetas <- c("LAG", "BIO", "KA", "VC", "CL", "PROP_ERR", "ADD_ERR")
estimated_thetas <- setdiff(thetas, "BIO") # Bioavailability is fixed
omegas <- c("LAG", "KA", "VC", "CL")

get_theta_values <- function(model, names) {
  return(vapply(names, function(x) (model |> campsismod::find(campsismod::Theta(name = x)))@value, numeric(1)))
}

get_omega_values <- function(model, names) {
  return(vapply(names, function(x) (model |> campsismod::find(campsismod::Omega(name = x)))@value, numeric(1)))
}

# Standard errors of the THETAs in the Campsis model
get_theta_se <- function(model, names) {
  uncertainty <- campsismod::get_uncertainty(model)
  return(uncertainty$se[match(paste0("THETA_", names), uncertainty$name)])
}

# Not converging
# test_that("FOCEi estimation works on warfarin and the model is updated", {
#   skip_on_cran()

#   settings <- EstimationSettings(method = "focei", control = list(print = 0L))
#   results <- quietly(estimate(warfarin_model(), warfarin_dataset(), settings))
#   fit <- results@fit

#   fit_df <- fit$parFixedDf # Has THETA_LAG, THETA_KA, THETA_VC, THETA_CL
#   fitted_model <- results@model
#   rows <- paste0("THETA_", thetas)
#   estimated_rows <- paste0("THETA_", estimated_thetas)

#   # THETAs are estimated on the natural scale
#   expect_equal(unname(get_theta_values(fitted_model, thetas)), fit_df[rows, "Estimate"])
#   expect_equal(unname(get_theta_values(fitted_model, thetas)), fit_df[rows, "Back-transformed"])

#   # Without mu-referencing, the CV% are given on the rows of the ETAs
#   expect_equal(unname(get_omega_values(fitted_model, omegas)), fit_df[paste0("ETA_", omegas), "BSV(CV%)"])

#   # Uncertainty on the estimated THETAs only, already on the natural scale
#   varcov <- campsismod::get_var_cov(fitted_model)
#   expect_setequal(colnames(varcov), estimated_rows)
#   expect_equal(get_theta_se(fitted_model, estimated_thetas), fit_df[estimated_rows, "SE"])
#   expect_equal(varcov[estimated_rows, estimated_rows], fit$cov[estimated_rows, estimated_rows])
# })

test_that("SAEM estimation works on warfarin and the model is updated", {
  skip_on_cran()

  settings <- EstimationSettings(method = "saem", control = list(nBurn = 20, nEm = 20, print = 0))
  results <- quietly(estimate(warfarin_model_mu(), warfarin_dataset(), settings))
  fit <- results@fit

  fit_df <- fit$parFixedDf # Has MU_LAG, MU_KA, MU_VC, MU_CL
  fitted_model <- results@model
  to_row <- function(names) paste0(ifelse(names %in% omegas, "MU_", "THETA_"), names)
  estimated_rows <- to_row(estimated_thetas)

  # Mu-referenced THETAs are transformed back to the natural scale
  expect_equal(unname(get_theta_values(fitted_model, thetas)), fit_df[to_row(thetas), "Back-transformed"])
  initial_values <- get_theta_values(warfarin_model_mu(), estimated_thetas)
  expect_true(all(get_theta_values(fitted_model, estimated_thetas) != initial_values))

  # With mu-referencing, the CV% are given on the rows of the mu-references
  expect_equal(unname(get_omega_values(fitted_model, omegas)), fit_df[to_row(omegas), "BSV(CV%)"])

  # Uncertainty on the estimated THETAs only
  varcov <- campsismod::get_var_cov(fitted_model)
  theta_names <- paste0("THETA_", estimated_thetas)
  expect_setequal(colnames(varcov), theta_names)

  # Delta method: SE(THETA) = THETA * SE(MU) for mu-referenced THETAs
  derivative <- ifelse(estimated_thetas %in% omegas, fit_df[estimated_rows, "Back-transformed"], 1)
  expect_equal(get_theta_se(fitted_model, estimated_thetas), unname(derivative * fit_df[estimated_rows, "SE"]))

  # Correlations between the estimates are not affected by the transformation
  expect_equal(
    unname(stats::cov2cor(varcov[theta_names, theta_names])),
    unname(stats::cov2cor(fit$cov[estimated_rows, estimated_rows]))
  )
})
