# ---- #
# Train a full distribution model with glm base model
test_that('Test controls and limits', {

  skip_on_cran()

  # No messages
  options(ibis.setupmessages = FALSE)

  # Load data
  # Background Raster
  background <- terra::rast(system.file('extdata/europegrid_50km.tif', package='ibis.iSDM',mustWork = TRUE))
  # Get test species
  virtual_points <- sf::st_read(system.file('extdata/input_data.gpkg', package='ibis.iSDM',mustWork = TRUE),'points',quiet = TRUE)
  virtual_range <- sf::st_read(system.file('extdata/input_data.gpkg', package='ibis.iSDM',mustWork = TRUE),'range',quiet = TRUE)
  # Get list of test predictors
  ll <- list.files(system.file('extdata/predictors/',package = 'ibis.iSDM',mustWork = TRUE),full.names = T)
  # Load them as rasters
  predictors <- terra::rast(ll);names(predictors) <- tools::file_path_sans_ext(basename(ll))

  # Now set them one up step by step
  x <- distribution(background) |>
    add_biodiversity_poipo(virtual_points, field_occurrence = 'Observed', name = 'Virtual points') |>
    add_predictors(predictors, transform = 'none',derivates = 'none')

  # Expect error
  expect_error(x |> add_limits_extrapolation(method = "nomethod"))

  # Add the various controls to see that they are working
  zones <- terra::as.factor( predictors$koeppen_50km )
  y <- x |> add_limits_extrapolation(layer = zones, method = "zones")
  expect_false(y$get_limits() |> is.Waiver())
  expect_length(y$get_limits(), 4) # Those are saved in limits in the object
  expect_true(x$get_limits() |> is.Waiver()) # Check that original object remains correct
  z <- y |> rm_limits()
  expect_true(z$get_limits() |> is.Waiver()) # Check that altered object remains correct
  expect_false(y$get_limits() |> is.Waiver()) # Check that original object remains correct

  # Add mcp limits
  y <- x |> add_limits_extrapolation(method = "mcp")
  expect_false(y$get_limits() |> is.Waiver())

  # Add NT2
  y <- x |> add_limits_extrapolation(method = "nt2")
  expect_false(y$get_limits() |> is.Waiver())

  # Add MESS
  y <- x |> add_limits_extrapolation(method = "mess")
  expect_false(y$get_limits() |> is.Waiver())

  # Train the model with limits set
  x <-  x |> add_limits_extrapolation(layer = zones, method = "zones")
  expect_length(x$get_limits(), 4)
  suppressWarnings(
    mod <- train(x |> engine_glm(), "test", inference_only = FALSE, only_linear = TRUE,
                 varsel = "none", verbose = FALSE)
  )

  # Run a check (should work without errors at least)
  expect_no_error( suppressMessages( check(mod) ) )

  # Expect true
  expect_true( mod$has_limits() )

  # --- #
  # Also try mess
  x <- x$rm_limits()
  x <-  x |> add_limits_extrapolation(method = "mess")
  expect_equal(x$get_limits()$limits_method, "mess")
  suppressWarnings(
    mod <- train(x |> engine_glm(), "test", inference_only = FALSE, only_linear = TRUE,
                 varsel = "none", verbose = FALSE)
  )

  # Expect true
  expect_true( mod$has_limits() )

  # Create a scenario object and reuse limits
  expect_no_error( scenario(mod, reuse_limits = TRUE) )

  # --- #
  # Bias control checks
  x <- x$rm_limits()
  x <- x |> add_control_bias(layer = predictors$hmi_mean_50km)
  # Train with bias
  expect_no_error(
    suppressWarnings(
      mod <- train(x |> engine_glm(), "test", inference_only = FALSE, only_linear = TRUE,
                   varsel = "none", verbose = FALSE)
    )
  )
  expect_true(utils::hasName(x$get_control(),"bias"))
  settings <- mod$settings
  expect_equal(settings$get("bias_variable"), "hmi_mean_50km")

  # Remove control
  y <- x |> rm_control()
  expect_true(utils::hasName(x$get_control(),"bias"))
  expect_length(y$get_control(), 0)

  # --- #
  # Add esm control
  x <- x$rm_control()
  x <- x |> add_control_esm(n_covs = 2)
  expect_true(utils::hasName(x$get_control(),"train"))
})


# Specifically test the case where the bias layer is NOT already in the
# predictor set, which triggers the code path that adds it during train().
test_that('Bias control works with GLM and GLMNET', {

  skip_on_cran()

  options(ibis.setupmessages = FALSE)

  # Load data
  background <- terra::rast(system.file('extdata/europegrid_50km.tif', package='ibis.iSDM', mustWork = TRUE))
  virtual_points <- sf::st_read(system.file('extdata/input_data.gpkg', package='ibis.iSDM', mustWork = TRUE), 'points', quiet = TRUE)
  ll <- list.files(system.file('extdata/predictors/', package = 'ibis.iSDM', mustWork = TRUE), full.names = TRUE)
  predictors <- terra::rast(ll)
  names(predictors) <- tools::file_path_sans_ext(basename(ll))

  # Use hmi as bias layer and remove it from the predictor set
  bias_layer <- predictors[['hmi_mean_50km']]
  predictors <- terra::subset(predictors, setdiff(names(predictors), 'hmi_mean_50km'))

  # Base distribution with scaled predictors and separate bias layer
  x <- distribution(background) |>
    add_biodiversity_poipo(virtual_points, field_occurrence = 'Observed', name = 'Virtual points') |>
    add_predictors(predictors, transform = 'scale', derivates = 'none') |>
    add_control_bias(layer = bias_layer, bias_value = 0)

  # --- GLM ---
  expect_no_error(
    suppressWarnings(
      mod_glm <- train(x |> engine_glm(), "test_bias_glm",
                       inference_only = FALSE, only_linear = TRUE,
                       varsel = "none", verbose = FALSE)
    )
  )
  expect_true(mod_glm$settings$get("bias_variable") == "hmi_mean_50km")

  # --- GLMNET ---
  skip_if_not_installed('glmnet')
  expect_no_error(
    suppressWarnings(
      mod_glmnet <- train(x |> engine_glmnet(), "test_bias_glmnet",
                          inference_only = FALSE, only_linear = TRUE,
                          varsel = "none", verbose = FALSE)
    )
  )
  expect_true(mod_glmnet$settings$get("bias_variable") == "hmi_mean_50km")
})

test_that('rm_control and rm_offset only remove the selected entry', {
  options(ibis.setupmessages = FALSE)
  d <- ibis_test_data(c("bio01_mean_50km", "bio19_mean_50km", "CLC3_312_mean_50km"))
  predictors <- d$predictors
  x <- distribution(d$background) |>
    add_predictors(predictors) |>
    add_control_bias(layer = predictors$bio01_mean_50km) |>
    add_control_esm(n_covs = 2)
  y <- rm_control(x, "bias")
  expect_named(y$get_control(), "train")
  expect_true(utils::hasName(x$get_control(), "bias")) # Original untouched

  x <- distribution(d$background) |>
    add_offset(layer = predictors$bio01_mean_50km) |>
    add_offset(layer = predictors$bio19_mean_50km)
  y <- rm_offset(x, "bio01_mean_50km")
  expect_equal(y$get_offset(), "bio19_mean_50km")
  expect_true(is.Waiver(rm_offset(y, "bio19_mean_50km")$offset))
})

test_that('ESM control aborts for unsupported engines and works with inference_only', {
  skip_if_not_installed("xgboost")
  options(ibis.setupmessages = FALSE)
  d <- ibis_test_data(c("bio01_mean_50km", "bio19_mean_50km", "CLC3_312_mean_50km"))
  x <- distribution(d$background) |>
    add_biodiversity_poipo(d$virtual_points, field_occurrence = 'Observed') |>
    add_predictors(d$predictors) |>
    add_control_esm(n_covs = 2)
  expect_error(train(x |> engine_xgboost(), inference_only = TRUE, verbose = FALSE),
               "support ESM")

  suppressWarnings(suppressMessages(
    fit <- train(x |> engine_glm(), inference_only = TRUE, verbose = FALSE)
  ))
  expect_s3_class(fit, "DistributionModel")
})
