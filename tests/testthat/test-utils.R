OVERWRITE_NON_REG_FILES <- FALSE

to_file <- function(code, path) {
  file_conn <- file(path)
  writeLines(code, file_conn)
  close(file_conn)
}

campsis_non_reg_path <- function(reg_filename) {
  return(file.path(getwd(), test_path(), "non_regression", "campsis", reg_filename))
}

mrgsolve_non_reg_path <- function(reg_filename) {
  return(file.path(getwd(), test_path(), "non_regression", "mrgsolve", paste0(reg_filename, ".txt")))
}

rxode_non_reg_path <- function(reg_filename) {
  return(file.path(getwd(), test_path(), "non_regression", "rxode", paste0(reg_filename, ".txt")))
}

nlmixr_non_reg_path <- function(reg_filename) {
  return(file.path(getwd(), test_path(), "non_regression", "nlmixr", paste0(reg_filename, ".txt")))
}

nlmixr_non_reg_test <- function(nlmod, reg_filename) {
  nlmod_code <- nlmod %>% to_string()
  if (OVERWRITE_NON_REG_FILES) {
    to_file(nlmod_code, nlmixr_non_reg_path(reg_filename))
  }
  expected_nlmod_code <- readLines(con = nlmixr_non_reg_path(reg_filename)) %>% paste0(collapse = "\n")
  expect_equal(nlmod_code, expected_nlmod_code)
}

campsis_non_reg_test <- function(model, reg_filename) {
  if (OVERWRITE_NON_REG_FILES) {
    model %>% write(file = campsis_non_reg_path(reg_filename))
  }
  expected_model <- read.campsis(file = campsis_non_reg_path(reg_filename))
  expect_equal(model, expected_model)
}

mrgsolve_non_reg_test <- function(mrgmod, reg_filename) {
  mrgmod_code <- mrgmod %>% to_string()
  if (OVERWRITE_NON_REG_FILES) {
    to_file(mrgmod_code, mrgsolve_non_reg_path(reg_filename))
  }
  expected_mrgmod_code <- readLines(con = mrgsolve_non_reg_path(reg_filename)) %>% paste0(collapse = "\n")
  expect_equal(mrgmod_code, expected_mrgmod_code)
}

rxode_non_reg_test <- function(rxmod, reg_filename) {
  rxmod_code <- rxmod@code %>% paste0(collapse = "\n")
  if (OVERWRITE_NON_REG_FILES) {
    to_file(rxmod_code, rxode_non_reg_path(reg_filename))
  }
  expected_rxmod_code <- readLines(con = rxode_non_reg_path(reg_filename)) %>% paste0(collapse = "\n")
  expect_equal(rxmod_code, expected_rxmod_code)
}

read_campsis_model_no_params <- function(file) {
  # Only first warning is actually checked
  model <- expect_warning(read.campsis(file), regexp = "No file '(theta|omega|sigma)\\.csv' could be found")
  return(model)
}

on_cran <- function() {
  # Copied from testthat:::on_cran()
  return(!interactive() && !env_var_is_true("NOT_CRAN"))
}

env_var_is_true <- function(x) {
  return(isTRUE(as.logical(Sys.getenv(x, "false"))))
}

skip_performance_tests <- function() {
  # On CRAN, default value is TRUE
  # FALSE otherwise
  return(get_campsisfit_option(name = "SKIP_PERFORMANCE_TESTS", default = on_cran()))
}
