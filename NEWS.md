# campsisfit 0.1.0

* Initial version.
* `estimate()` fits a Campsis model with nlmixr2 and returns an `EstimationResults` object holding the Campsis model with the estimated THETAs and OMEGAs (OMEGA types such as `cv%` are preserved), the settings and the nlmixr2 fit.
* `write_results()` writes the estimation results to a folder (`model.json`, `settings.json` and `fit.rds`).
* `EstimationSettings()` S7 class (estimation method and nlmixr2 control options), with JSON import/export (`read_settings()`, `write_settings()`, `to_json()`).
* `estimate()` accepts a Campsis dataset (see `campsis::Dataset()`) as well as a data frame. A Campsis dataset is converted with `campsis_dataset_to_tibble()`, which exports it to rxode2 with a model deprived of its OMEGAs, so that no ETAs are generated.
