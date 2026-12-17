# Regression tests that every engine treats point processes, offsets and tuning the same way:
# maps are intensities per grid cell (DWPR exposure), train() and project() agree,
# offsets enter train, project and partial, and tuned hyperparameters are used.
# One block per engine, so a missing package only skips its own engine.
# Helpers and the fit cache are in helper-engines.R.

test_that("GLM: intensities per cell, point weights and offsets", {
  skip_on_cran()
  d <- engine_test_data()

  mod <- fit_engine_cached("glm", d, engine_glm)
  expect_s3_class(mod$get_data("fit_best"), "glm")
  expect_train_equals_project(mod)
  expect_sum_near_records(mod, d)
  expect_weight_ratio(d, engine_glm)

  mod_o <- fit_engine(d, engine_glm, offset = TRUE)
  expect_train_equals_project(mod_o)
  expect_s3_class(mod_o$partial(x.var = "bio01_mean_50km", plot = FALSE), "data.frame")
  # The offset changes the map
  expect_false(isTRUE(all.equal(terra::values(mod_o$get_data("prediction")[["mean"]]),
                                terra::values(mod$get_data("prediction")[["mean"]]))))
})

test_that("GLMNET: intensities per cell, point weights, offsets and alpha tuning", {
  skip_on_cran()
  skip_if_not_installed("glmnet")
  skip_if_not_installed("glmnetUtils")
  d <- engine_test_data()

  mod <- fit_engine(d, engine_glmnet)
  expect_train_equals_project(mod)
  expect_sum_near_records(mod, d)
  expect_weight_ratio(d, engine_glmnet)

  mod <- fit_engine(d, engine_glmnet, offset = TRUE)
  expect_train_equals_project(mod)
  expect_true(mod$get_data("fit_best")$glmnet.fit$offset)
  expect_s3_class(mod$partial(x.var = "bio01_mean_50km", plot = FALSE), "data.frame")

  # The alpha with the lowest cross-validated error is used for prediction
  fake_cva <- list(modlist = list(list(cvup = c(3, 2)), list(cvup = c(1, 5)), list(cvup = 4)))
  expect_equal(best_alpha_index(fake_cva), 2)
  mod <- fit_engine(d, engine_glmnet, optim_hyperparam = TRUE)
  expect_s3_class(mod$get_data("fit_best"), "cva.glmnet")
  expect_train_equals_project(mod)
})

test_that("XGBOOST: intensities per cell, offsets and early stopping", {
  skip_on_cran()
  skip_if_not_installed("xgboost")
  d <- engine_test_data()

  mod <- fit_engine_cached("xgboost", d, function(x) engine_xgboost(x, iter = 200, learning_rate = 0.1))
  expect_train_equals_project(mod)
  expect_sum_near_records(mod, d)

  mod <- fit_engine(d, function(x) engine_xgboost(x, iter = 50, learning_rate = 0.1), offset = TRUE)
  expect_train_equals_project(mod)
  expect_s3_class(mod$partial(x.var = "bio01_mean_50km", plot = FALSE), "data.frame")

  # Early stopping sets the number of rounds (a high learning rate overfits within ~200 rounds)
  mod <- fit_engine(d, function(x) engine_xgboost(x, iter = 500, learning_rate = 0.9),
                    optim_hyperparam = TRUE)
  expect_lt(xgboost::xgb.get.num.boosted.rounds(mod$get_data("fit_best")), 500)
})

test_that("BREG: intensities per cell and offsets", {
  skip_on_cran()
  skip_if_not_installed("BoomSpikeSlab")
  d <- engine_test_data()

  mod <- fit_engine(d, function(x) engine_breg(x, iter = 200))
  expect_train_equals_project(mod)
  expect_sum_near_records(mod, d)

  mod <- fit_engine(d, function(x) engine_breg(x, iter = 200), offset = TRUE)
  expect_train_equals_project(mod)
  expect_s3_class(mod$partial(x.var = "bio01_mean_50km", plot = FALSE), "data.frame")
})

test_that("GDB: intensities per cell, offsets and cross-validated stopping", {
  skip_on_cran()
  skip_if_not_installed("mboost")
  d <- engine_test_data()

  mod <- fit_engine(d, function(x) engine_gdb(x, iter = 200))
  expect_train_equals_project(mod)
  expect_sum_near_records(mod, d)

  mod <- fit_engine(d, function(x) engine_gdb(x, iter = 100), offset = TRUE)
  expect_train_equals_project(mod)

  mod <- fit_engine(d, function(x) engine_gdb(x, iter = 50), optim_hyperparam = TRUE)
  expect_s3_class(mod$get_data("fit_cv"), "cvrisk")
})

test_that("BART: presence-only data is fitted as binary and offsets are used", {
  skip_on_cran()
  skip_if_not_installed("dbarts")
  d <- engine_test_data()

  mod <- fit_engine(d, function(x) engine_bart(x, iter = 20, nburn = 20, chains = 1), offset = TRUE)
  # dbarts cannot fit a Poisson process: presence-only data is fitted as binary
  expect_equal(mod$model$biodiversity[[1]]$family, "binomial")
  r <- terra::global(mod$get_data("prediction")[["mean"]], "range", na.rm = TRUE)
  expect_true(r[1, 1] >= 0 && r[1, 2] <= 1)
  expect_train_equals_project(mod, tolerance = 0.05)
})

test_that("SCAMPR: a model is fitted when tuning is requested", {
  skip_on_cran()
  skip_if_not_installed("scampr")
  d <- engine_test_data()

  mod <- fit_engine(d, engine_scampr, optim_hyperparam = TRUE)
  expect_false(is.Waiver(mod$get_data("fit_best")))
  expect_sum_near_records(mod, d)
})

test_that("Engines do not modify the shared Engine and DistributionModel classes", {
  skip_on_cran()
  skip_if_not_installed("xgboost")
  d <- engine_test_data()

  # Reuses the fits from above: the XGBoost model was created after the GLM one
  mod_glm <- fit_engine_cached("glm", d, engine_glm)
  mod_xgb <- fit_engine_cached("xgboost", d, function(x) engine_xgboost(x, iter = 200, learning_rate = 0.1))

  # Methods are set on per-engine subclasses only
  expect_null(Engine$public_methods$train)
  expect_null(Engine$public_methods$setup)
  expect_null(DistributionModel$public_methods$project)
  expect_null(DistributionModel$public_methods$partial)
  expect_null(DistributionModel$public_methods$get_coefficients)

  # Each model keeps its own methods
  expect_s3_class(mod_glm$get_data("fit_best"), "glm")
  expect_train_equals_project(mod_glm)
  expect_train_equals_project(mod_xgb)

  # Writing a GLM model no longer depends on which engine ran before
  f <- tempfile(fileext = ".tif")
  expect_no_error(suppressMessages(write_output(mod_glm, f)))
  expect_true(file.exists(f))

  # Point process intensities are on the same scale across engines
  expect_lt(abs(log10(prediction_sum(mod_glm) / prediction_sum(mod_xgb))), 0.5)

  skip_if_not_installed("INLA")
  x <- distribution(d$background) |> add_predictors(d$predictors)
  suppressMessages(engine_inla(x))
  expect_false("create_mesh" %in% names(engine_glm(x)$engine))
})
