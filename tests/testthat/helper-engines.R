# Shared setup for the engine regression tests (test_engineConsistency.R, test_trainINLA.R).
# testthat sources helper files before the tests run.

# Small poipo setup: three predictors and a moderate log-scale offset
engine_test_data <- function(){
  background <- terra::rast(system.file('extdata/europegrid_50km.tif', package='ibis.iSDM',mustWork = TRUE))
  virtual_points <- sf::st_read(system.file('extdata/input_data.gpkg', package='ibis.iSDM',mustWork = TRUE),'points',quiet = TRUE)
  ll <- list.files(system.file('extdata/predictors/',package = 'ibis.iSDM',mustWork = TRUE),full.names = TRUE)
  ll <- ll[grep("bio01|bio19|ndvi", ll)]
  predictors <- terra::rast(ll); names(predictors) <- tools::file_path_sans_ext(basename(ll))
  ofs <- terra::scale(predictors$bio19_mean_50km) * 0.3
  names(ofs) <- "test_offset"
  list(background = background, points = virtual_points, predictors = predictors, offset = ofs)
}

fit_engine <- function(d, engine, offset = FALSE, weight = 1, ...){
  options("ibis.setupmessages" = FALSE)
  x <- distribution(d$background) |>
    add_biodiversity_poipo(d$points, field_occurrence = 'Observed', name = 'Virtual points', weight = weight) |>
    add_predictors(d$predictors, transform = 'none', derivates = 'none')
  if(offset) x <- x |> add_offset(d$offset)
  x <- engine(x)
  suppressWarnings(suppressMessages(
    train(x, "test", inference_only = FALSE, only_linear = TRUE, varsel = "none", verbose = FALSE, ...)
  ))
}

# Fits that several tests read are kept for the whole run under a key.
# Only use this for fits that the tests do not modify.
.engine_fit_cache <- new.env(parent = emptyenv())
fit_engine_cached <- function(key, d, engine, ...){
  if(is.null(.engine_fit_cache[[key]])) .engine_fit_cache[[key]] <- fit_engine(d, engine, ...)
  .engine_fit_cache[[key]]
}

prediction_sum <- function(mod){
  terra::global(mod$get_data("prediction")[["mean"]], "sum", na.rm = TRUE)[, 1]
}

# The train() map and project() on the same predictors must agree
expect_train_equals_project <- function(mod, tolerance = 0.01){
  tr <- mod$get_data("prediction")[["mean"]]
  pr <- suppressWarnings(suppressMessages(mod$project(mod$model$predictors)))[[1]]
  v <- terra::values(c(tr, pr), mat = TRUE)
  v <- v[stats::complete.cases(v), , drop = FALSE]
  expect_gt(nrow(v), 100)
  expect_equal(v[, 2], v[, 1], tolerance = tolerance)
}

# For a point process fitted with DWPR weights the intensities per cell sum
# to about the number of presence records
expect_sum_near_records <- function(mod, d, factor = 3){
  s <- prediction_sum(mod)
  n <- sum(d$points$Observed)
  expect_gt(s, n / factor)
  expect_lt(s, n * factor)
}

# User point weights enter the likelihood (they used to be divided out of the DWPR weight,
# and glm/glmnet read the DWPR column as case weights). Weight 10 on half the records
# raises the total intensity about (10 + 1) / 2 = 5.5 times.
# Aggregation to grid cells would reset per-point weights, so it is turned off here.
expect_weight_ratio <- function(d, engine){
  xy <- sf::st_coordinates(d$points)
  mod_u <- fit_engine(d, engine, aggregate_observations = FALSE)
  mod_w <- fit_engine(d, engine, weight = ifelse(xy[, 1] < stats::median(xy[, 1]), 10, 1),
                      aggregate_observations = FALSE)
  ratio <- prediction_sum(mod_w) / prediction_sum(mod_u)
  expect_gt(ratio, 4)
  expect_lt(ratio, 7)
}
