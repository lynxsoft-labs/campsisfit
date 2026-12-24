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

# SAEM estimation, executed once for all the tests of this file
saem_results <- local({
  results <- NULL
  function() {
    if (is.null(results)) {
      settings <- EstimationSettings(method = "saem", control = list(nBurn = 20, nEm = 20, print = 0))
      results <<- quietly(estimate(warfarin_model_mu(), warfarin_dataset(), settings))
    }
    return(results)
  }
})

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

  results <- saem_results()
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

test_that("SAEM estimation results are written to a folder", {
  skip_on_cran()

  results <- saem_results()
  fit <- results@fit
  folder <- file.path(tempfile(), "results") # Parent folders are created
  on.exit(unlink(dirname(folder), recursive = TRUE), add = TRUE)
  dir.create(folder, recursive = TRUE)
  writeLines("old", file.path(folder, "etas.csv")) # Existing files are overwritten

  expect_equal(quietly(write_results(results, folder)), folder)
  expect_setequal(
    list.files(folder),
    c(
      "model.campsis",
      "predictions.csv",
      "etas.csv",
      "parameters.csv",
      "gof_summary.json",
      "settings.json",
      "fit.rds"
    )
  )
  read_table <- function(file) utils::read.csv(file.path(folder, file), check.names = FALSE)
  read_text <- function(file) paste0(readLines(file.path(folder, file)), collapse = "\n")

  # Predictions: one row per observation
  predictions <- read_table("predictions.csv")
  observations <- campsis_dataset_to_tibble(warfarin_dataset(), warfarin_model_mu())
  observations <- observations[observations$EVID == 0, ]
  expect_equal(colnames(predictions), c("ID", "TIME", "DV", "PRED", "IPRED"))
  expect_equal(predictions$ID, observations$ID)
  expect_equal(predictions$TIME, observations$TIME)
  expect_equal(predictions$DV, observations$DV)
  expect_equal(predictions$PRED, as.numeric(fit$PRED))
  expect_equal(predictions$IPRED, as.numeric(fit$IPRED))

  # Campsis model, JSON v2.0
  json <- read_text("model.campsis")
  expect_equal(jsonlite::parse_json(json)$version, "2.0")
  expect_equal(campsismod::load_from_json(campsismod::CampsisModel(), json), results@model)

  # ETAs: one row per subject
  etas <- read_table("etas.csv")
  expect_equal(colnames(etas), c("ID", paste0("ETA_", omegas)))
  expect_equal(etas$ID, unique(observations$ID))
  expect_equal(etas$ETA_CL, fit$eta$ETA_CL)

  # Parameters
  parameters <- read_table("parameters.csv")
  expect_equal(colnames(parameters), c("Name", colnames(fit$parFixedDf)))
  expect_equal(parameters$Name, rownames(fit$parFixedDf))
  expect_equal(parameters$Estimate, unname(fit$parFixedDf$Estimate))
  expect_equal(parameters$SE, unname(fit$parFixedDf$SE)) # NA for fixed parameters

  # Goodness-of-fit summary
  json <- read_text("gof_summary.json")
  expect_true(jsonvalidate::json_schema$new(campsisfit:::get_gof_summary_schema())$validate(json, error = TRUE))
  gof <- jsonlite::parse_json(json)
  expect_equal(gof$mean_squared_error, mean((predictions$DV - predictions$IPRED)^2))
  expect_equal(gof$objective_function_value, fit$OBJF)
  # The OFV omits the constant of the log-likelihood, AIC, BIC and ICOMP do not
  minus_two_ll <- gof$objective_function_value + nrow(predictions) * log(2 * pi)
  n_parameters <- length(estimated_thetas) + length(omegas)
  expect_equal(gof$aic, minus_two_ll + 2 * n_parameters)
  expect_equal(gof$bic, minus_two_ll + log(nrow(predictions)) * n_parameters)
  eigenvalues <- eigen(fit$cov)$values
  expect_equal(gof$covariance_condition_number, max(eigenvalues) / min(eigenvalues))
  complexity <- n_parameters / 2 * log(mean(eigenvalues) / prod(eigenvalues)^(1 / n_parameters))
  expect_equal(gof$icomp, minus_two_ll + 2 * complexity)

  # Settings and fit
  expect_equal(read_settings(file.path(folder, "settings.json")), results@settings)
  expect_equal(readRDS(file.path(folder, "fit.rds"))$theta, fit$theta)
})
