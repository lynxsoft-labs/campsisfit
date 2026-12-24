gof_schema <- function() {
  return(jsonvalidate::json_schema$new(campsisfit:::get_gof_summary_schema()))
}

test_that("ICOMP penalises the complexity of the covariance matrix", {
  # Arithmetic mean of the eigenvalues is 2.5, geometric mean is 2
  expect_equal(campsisfit:::compute_icomp(100, cov = diag(c(1, 4))), 100 + 2 * log(2.5 / 2))

  # No complexity if the estimates are independent, with the same variance
  expect_equal(campsisfit:::compute_icomp(100, cov = diag(3)), 100)

  # The product of the eigenvalues underflows
  expect_equal(campsisfit:::compute_icomp(100, cov = diag(1e-12, nrow = 40)), 100)
})

test_that("ICOMP is not available without a positive definite covariance matrix", {
  expect_identical(campsisfit:::compute_icomp(100, cov = NULL), NA_real_)
  expect_identical(campsisfit:::compute_icomp(100, cov = diag(c(1, 0))), NA_real_)
  expect_identical(campsisfit:::compute_icomp(100, cov = diag(c(1, NA))), NA_real_)
})

test_that("Goodness-of-fit summary without covariance matrix is valid against the schema", {
  skip_on_cran()
  model <- campsismod::read.campsis(test_path("models", "theo_sd_model.json"))
  dataset <- campsis::Dataset(json = test_path("datasets", "theo_sd.json"))
  settings <- EstimationSettings(control = list(print = 0, maxOuterIterations = 0, covMethod = ""))
  results <- suppressMessages(suppressWarnings(estimate(model, dataset, settings)))

  gof <- campsisfit:::compute_gof_summary(results@fit)
  expect_identical(gof$covariance_condition_number, NA_real_)
  expect_identical(gof$icomp, NA_real_)
  json <- campsisfit:::gof_summary_to_json(gof)
  expect_match(json, "\"icomp\": null", fixed = TRUE)
  expect_true(gof_schema()$validate(json, error = TRUE))
})

test_that("All metrics are required by the schema", {
  schema <- jsonlite::read_json(campsisfit:::get_gof_summary_schema())
  metrics <- c(
    "mean_squared_error",
    "objective_function_value",
    "aic",
    "bic",
    "covariance_condition_number",
    "icomp"
  )
  expect_equal(names(schema$properties), metrics)
  expect_equal(unlist(schema$required), metrics)
  expect_false(gof_schema()$validate('{"aic": 1}'))
})
