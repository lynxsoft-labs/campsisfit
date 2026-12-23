test_folder <- file.path(getwd(), test_path())

types_model <- function() {
  return(
    campsismod::CampsisModel() |>
      campsismod::add(campsismod::Theta(name = "CL", index = 1, value = 3)) |>
      campsismod::add(campsismod::Theta(name = "UNUSED", index = 2, value = 1)) |>
      campsismod::add(campsismod::Omega(name = "CL", index = 1, index2 = 1, value = 25, type = "cv%")) |>
      campsismod::add(campsismod::Omega(name = "VC", index = 2, index2 = 2, value = 0.3, type = "sd")) |>
      campsismod::add(campsismod::Omega(name = "CL_VC", index = 2, index2 = 1, value = 0.5, type = "cor")) |>
      campsismod::add(campsismod::Omega(name = "KA", index = 3, index2 = 3, value = 0.2, type = "cv")) |>
      campsismod::add(campsismod::Omega(name = "Q", index = 4, index2 = 4, value = 0.1, type = "var")) |>
      campsismod::add(campsismod::Sigma(name = "RUV", index = 1, index2 = 1, value = 1, type = "var"))
  )
}

get_value <- function(model, x) {
  return((model |> campsismod::find(x))@value)
}

test_that("Estimated parameters are written back and keep their type", {
  etas <- c("ETA_CL", "ETA_VC", "ETA_KA")
  omega <- matrix(c(0.09, 0.03, 0, 0.03, 0.04, 0, 0, 0, 0.16), nrow = 3, dimnames = list(etas, etas))
  model <- campsisfit:::update_model_parameters(types_model(), theta = c(THETA_CL = 5), omega = omega)

  expect_equal(model |> get_value(campsismod::Theta(name = "CL")), 5)
  expect_equal(model |> get_value(campsismod::Omega(name = "CL")), 100 * sqrt(exp(0.09) - 1))
  expect_equal(model |> get_value(campsismod::Omega(name = "VC")), 0.2)
  expect_equal(model |> get_value(campsismod::Omega(name = "CL_VC")), 0.03 / sqrt(0.09 * 0.04))
  expect_equal(model |> get_value(campsismod::Omega(name = "KA")), sqrt(exp(0.16) - 1))
  expect_equal((model |> campsismod::find(campsismod::Omega(name = "CL")))@type, "cv%")

  # Standardised values are the estimates
  expect_equal(campsismod::rxode_matrix(model, type = "omega")[etas, etas], omega)

  # Parameters without estimate are left unchanged
  expect_equal(model |> get_value(campsismod::Theta(name = "UNUSED")), 1)
  expect_equal(model |> get_value(campsismod::Omega(name = "Q")), 0.1)
  expect_equal(model |> get_value(campsismod::Sigma(name = "RUV")), 1)
})

mu_ref_covariates_model <- function() {
  return(campsismod::read.campsis(file.path(test_folder, "models", "1cpt_fo_mu_ref_covariates.json")))
}

test_that("Mu-referenced THETAs are written back on the natural scale", {
  theta <- c(MU_KA = log(1.5), MU_VC = log(8), MU_CL = log(0.2), THETA_CL_WT = 0.8, THETA_PROP_RUV = 0.15)
  model <- campsisfit:::update_model_parameters(mu_ref_covariates_model(), theta = theta, omega = NULL)

  expect_equal(model |> get_value(campsismod::Theta(name = "KA")), 1.5)
  expect_equal(model |> get_value(campsismod::Theta(name = "VC")), 8)
  expect_equal(model |> get_value(campsismod::Theta(name = "CL")), 0.2)

  # Covariate effects and residual errors are not log-transformed
  expect_equal(model |> get_value(campsismod::Theta(name = "CL_WT")), 0.8)
  expect_equal(model |> get_value(campsismod::Theta(name = "PROP_RUV")), 0.15)

  # No estimate
  expect_equal(model |> get_value(campsismod::Theta(name = "VC_WT")), 1)
})

test_that("Fixed mu-referenced THETAs are left strictly unchanged", {
  model <- mu_ref_covariates_model()
  vc <- model |> campsismod::find(campsismod::Theta(name = "VC"))
  vc@fix <- TRUE
  model <- model |> campsismod::replace(vc)
  updated <- campsisfit:::update_model_parameters(model, theta = c(MU_VC = log(10)), omega = NULL)
  expect_identical(updated |> get_value(campsismod::Theta(name = "VC")), 10)
})

test_that("Covariance matrix of the THETAs is translated with the delta method", {
  theta <- c(MU_VC = log(8), MU_CL = log(0.2), THETA_CL_WT = 0.8)
  names <- c("MU_VC", "MU_CL", "THETA_CL_WT", "om.ETA_CL")
  sd <- diag(c(0.1, 0.2, 0.3, 0.4))
  cor <- matrix(0.5, nrow = 4, ncol = 4)
  diag(cor) <- 1
  cov <- sd %*% cor %*% sd
  dimnames(cov) <- list(names, names)
  model <- campsisfit:::update_model_parameters(mu_ref_covariates_model(), theta = theta, omega = NULL, cov = cov)

  # Var(exp(MU)) = exp(MU)^2 * Var(MU), uncertainty on OMEGAs is discarded
  varcov <- model@parameters@varcov
  expected_names <- c("THETA_VC", "THETA_CL", "THETA_CL_WT")
  expect_equal(dimnames(varcov), list(expected_names, expected_names))
  expect_equal(unname(diag(varcov)), c(8 * 0.1, 0.2 * 0.2, 0.3)^2)
  expect_equal(varcov["THETA_VC", "THETA_CL"], 8 * 0.2 * cov["MU_VC", "MU_CL"])
  expect_equal(varcov["THETA_CL", "THETA_CL_WT"], 0.2 * cov["MU_CL", "THETA_CL_WT"])
  expect_true(isSymmetric(varcov))

  # The matrix is preserved in JSON
  file <- tempfile(fileext = ".json")
  on.exit(unlink(file), add = TRUE)
  campsismod::write(model, file = file, version = "2.0")
  expect_equal(campsismod::read.campsis(file)@parameters@varcov, varcov)

  # A previous matrix does not apply to the new estimates
  updated <- campsisfit:::update_model_parameters(model, theta = theta, omega = NULL)
  expect_null(campsismod::get_var_cov(updated))
})

test_that("Estimation results only accept a Campsis model", {
  expect_error(EstimationResults(model = "model"), regexp = "@model must be")
  results <- EstimationResults(model = types_model(), settings = EstimationSettings(), fit = list(objf = 100))
  expect_output(print(results), "Estimation method: focei")
  expect_output(print(results), "Objective function value: 100")
})

test_that("Estimation results are written to a folder", {
  model <- campsismod::read.campsis(file.path(test_folder, "models", "theo_sd_model.json"))
  settings <- EstimationSettings(method = "saem", control = list(nBurn = 20))
  results <- EstimationResults(model = model, settings = settings, fit = list(objf = 100))
  folder <- file.path(tempfile(), "results") # Parent folders are created
  on.exit(unlink(dirname(folder), recursive = TRUE), add = TRUE)

  expect_equal(write_results(results, folder), folder)
  expect_setequal(list.files(folder), c("model.json", "settings.json", "fit.rds"))
  expect_equal(campsismod::read.campsis(file.path(folder, "model.json")), model)
  expect_equal(read_settings(file.path(folder, "settings.json")), settings)
  expect_equal(readRDS(file.path(folder, "fit.rds")), list(objf = 100))

  # Existing files are overwritten
  results@fit <- list(objf = 50)
  write_results(results, folder)
  expect_equal(readRDS(file.path(folder, "fit.rds")), list(objf = 50))
})

test_that("Arguments of write_results are checked", {
  results <- EstimationResults(model = types_model(), settings = EstimationSettings(), fit = list())
  expect_error(write_results("results", tempfile()), regexp = "EstimationResults object")
  expect_error(write_results(results, c("a", "b")), regexp = "single, non-empty path")
  file <- tempfile()
  writeLines("", file)
  on.exit(unlink(file), add = TRUE)
  expect_error(write_results(results, file), regexp = "is a file, not a folder")
})
