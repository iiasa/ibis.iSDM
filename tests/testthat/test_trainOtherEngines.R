# Train a full distribution model with XGBoost
test_that('Train a distribution model with XGboost', {

  skip_if_not_installed('xgboost')

  skip_on_cran()

  suppressWarnings( requireNamespace('xgboost', quietly = TRUE) )

  # Set to verbose
  options("ibis.setupmessages" = FALSE)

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
    add_predictors(predictors, transform = 'none',derivates = 'none') |>
    engine_xgboost(iter = 2000)

  # Make a check
  expect_no_error( check(x) )

  # Train the model
  expect_no_error(
    suppressWarnings(
      mod <- train(x, "test", inference_only = FALSE, only_linear = TRUE,
                   varsel = "none", verbose = FALSE)
    )
  )

  # Run a check (should work without errors at least)
  expect_no_error( suppressMessages( check(mod) ) )

  # Also check with factor variable
  # One of them (Köppen) is a factor, we will now convert this to a true factor variable
  predictors$koeppen_50km <- terra::as.factor(predictors$koeppen_50km)
  x <- distribution(background) |>
    add_biodiversity_poipo(virtual_points, field_occurrence = 'Observed', name = 'Virtual points') |>
    add_predictors(predictors, transform = 'none',derivates = 'none') |>
    engine_xgboost(iter = 100)
  # Train again
  expect_no_error(
    suppressWarnings(
      mod2 <- train(x, "test", inference_only = FALSE, only_linear = TRUE,
                   varsel = "none", verbose = FALSE)
    )
  )
  # ---- #

  # Expect summary
  expect_s3_class(summary(mod), "data.frame")
  expect_s3_class(mod$show_duration(), "difftime")
  expect_equal(length(mod$show_rasters()), 1) # Now predictions found

  # --- #
  # Project
  expect_s4_class(project(mod, predictors), "SpatRaster")

  # --- #
  # Some checks
  expect_true("get_data" %in% names(mod))
  expect_true("plot" %in% names(mod))
  expect_true("summary" %in% names(mod))

  # Test some basic non-sense calculations
  suppressMessages(tr <- threshold(mod))
  expect_type(tr$get_thresholdvalue(), "double")
  ex <- ensemble(mod, mod)
  expect_s4_class(ex, "SpatRaster")

  # Can we get a centroid from both objects
  expect_s3_class(mod$get_centroid(), "sf")
  expect_s3_class(tr$get_centroid(), "sf")

  # Do priors work
  pp <- priors(
    XGBPrior("CLC3_132_mean_50km", hyper = "positive"), # Always retain positive Forest
    XGBInteractionPrior(c("CLC3_132_mean_50km", "bio01_mean_50km"))
  )
  expect_no_error(
    suppressWarnings(
      mod2 <- x |> add_priors(pp) |> train(only_linear = FALSE, verbose = TRUE)
    )
  )
  expect_equal(
    mod2$settings$get("interaction_constraints"),
    list(interaction_constraints = list(c(
      match("CLC3_132_mean_50km", mod2$model$predictors_names) - 1L,
      match("bio01_mean_50km", mod2$model$predictors_names) - 1L
    )))
  )
  expect_true("monotone_constraints" %in% names(mod2$settings$data))

  # Some partial calculations
  expect_no_error(ex <- partial(mod2, x.var = "CLC3_132_mean_50km"))
  expect_s3_class(ex, 'data.frame')

  # Spartial
  expect_no_error(ex <- spartial(mod, x.var = "CLC3_132_mean_50km"))
  expect_s4_class(ex, "SpatRaster")

  ex_sd <- ensemble(mod, mod, uncertainty = "sd")
  ex_range <- ensemble(mod, mod, uncertainty = "range")
  # ex_pca <- ensemble(mod, mod, uncertainty = "pca") # MJ: Some weird terra downstream fixes broke this at the moment?

  expect_named(object = ex_sd, expected = c("ensemble_mean", "sd_mean"))
  expect_named(object = ex_range, expected = c("ensemble_mean", "range_mean"))
  # expect_named(object = ex_pca, expected = c("ensemble_mean", "pca_mean"))

  # Do ensemble partials work?
  expect_no_error(ex <- ensemble_partial(mod,mod, x.var = "CLC3_312_mean_50km"))
  expect_s3_class(ex, 'data.frame')

  # Do ensemble spartials work
  mod2 <- x |> train(only_linear = TRUE)
  expect_no_error(ex <- ensemble_spartial(mod,mod2, x.var = "CLC3_312_mean_50km"))
  expect_true(is.Raster(ex))

  # Get layer
  expect_s4_class(mod |> get_data(), "SpatRaster")

  skip_if_not_installed('stars')
  # Make a dummy projection with the same data
  future_dummy <- predictors
  terra::time(future_dummy) <- rep("2020-01-01", terra::nlyr(future_dummy)) |> as.Date()
  expect_no_error(
    scenario(mod,copy_model = TRUE) |> add_predictors(future_dummy) |> project()
  )
})

# ---- #
# Train a full distribution model with Breg
test_that('Train a distribution model with Breg', {

  skip_if_not_installed('BoomSpikeSlab')

  skip_on_cran()

  suppressWarnings( requireNamespace('BoomSpikeSlab', quietly = TRUE) )

  # Set to verbose
  options("ibis.setupmessages" = FALSE)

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
    add_predictors(predictors, transform = 'none',derivates = 'none') |>
    engine_breg(iter = 100, type = "response")

  # Run a check (should work without errors at least)
  expect_no_warning( suppressMessages( check(x) ) )

  # Train the model
  suppressWarnings(
    mod <- train(x, "test", inference_only = FALSE, only_linear = TRUE,
                 varsel = "none", verbose = FALSE)
  )
  expect_no_error(suppressMessages(check(mod)))

  # Expect summary
  expect_s3_class(summary(mod), "data.frame")
  expect_s3_class(mod$show_duration(), "difftime")
  expect_equal(length(mod$show_rasters()), 1) # Now predictions found

  # --- #
  # Some checks
  expect_true("get_data" %in% names(mod))
  expect_true("plot" %in% names(mod))
  expect_true("summary" %in% names(mod))

  # Test some basic non-sense calculations
  tr <- threshold(mod)
  expect_type(tr$get_thresholdvalue(), "double")

  # Can we get a centroid from both objects
  expect_s3_class(mod$get_centroid(), "sf")
  expect_s3_class(tr$get_centroid(), "sf")

  # Does normal spartial work as expected?
  expect_no_error(ex <- spartial(mod, x.var = "CLC3_312_mean_50km") )

  ex <- ensemble(mod, mod)
  expect_s4_class(ex, "SpatRaster")

  # Do ensemble partials work?
  expect_no_error(ex <- ensemble_partial(mod,mod, x.var = "CLC3_312_mean_50km"))
  expect_s3_class(ex, 'data.frame')

  # Do ensemble spartials work
  mod2 <- x |> train(only_linear = TRUE,verbose = FALSE)
  expect_no_error(ex <- ensemble_spartial(mod,mod2, x.var = "CLC3_312_mean_50km"))
  expect_true(is.Raster(ex))

  # Does limiting raster work?
  suppressMessages( expect_s4_class(limiting(mod, plot = FALSE), "SpatRaster") )

  # Get layer
  expect_s4_class(mod |> get_data(), "SpatRaster")

  skip_if_not_installed('stars')
  # Make a dummy projection with the same data
  future_dummy <- predictors
  terra::time(future_dummy) <- rep("2020-01-01", terra::nlyr(future_dummy)) |> as.Date()
  expect_no_error(
    scenario(mod,copy_model = TRUE) |> add_predictors(future_dummy,transform = 'none') |> project()  )
})

# ---- #
# Train a full distribution model with gdb
test_that('Train a distribution model with GDB', {

  skip_if_not_installed('mboost')

  skip_on_cran()

  suppressWarnings( requireNamespace('mboost', quietly = TRUE) )

  # Set to verbose
  options("ibis.setupmessages" = FALSE)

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
    add_predictors(predictors, transform = 'none',derivates = 'none') |>
    engine_gdb(iter = 1000)

  # Train the model
  suppressWarnings(
    mod <- train(x, "test", inference_only = FALSE, only_linear = TRUE,
                 varsel = "none", verbose = FALSE)
  )

  # Run a check (should work without errors at least)
  expect_no_error(suppressMessages(check(mod)))

  # Expect summary
  expect_s3_class(summary(mod), "data.frame")
  expect_s3_class(mod$show_duration(), "difftime")
  expect_equal(length(mod$show_rasters()), 1) # Now predictions found
  expect_s3_class(mod$settings, "Settings")

  # --- #
  # Some checks
  expect_true("get_data" %in% names(mod))
  expect_true("plot" %in% names(mod))
  expect_true("summary" %in% names(mod))

  # Test some basic non-sense calculations
  tr <- threshold(mod)
  expect_type(tr$get_thresholdvalue(), "double")

  # Can we get a centroid from both objects
  expect_s3_class(mod$get_centroid(), "sf")
  expect_s3_class(tr$get_centroid(), "sf")

  # Nor conventional partials work
  expect_no_error(ex <- partial(mod, x.var = "CLC3_312_mean_50km"))
  expect_s3_class(ex, 'data.frame')

  # Do spartials work
  expect_no_error(ex <- spartial(mod, x.var = "CLC3_312_mean_50km"))

  ex <- ensemble(mod, mod,uncertainty = "range")
  expect_s4_class(ex, "SpatRaster")

  # Do ensemble partials work?
  expect_no_error(ex <- ensemble_partial(mod,mod, x.var = "CLC3_312_mean_50km"))
  expect_s3_class(ex, 'data.frame')

  # Do ensemble spartials work
  mod2 <- x |> train(only_linear = TRUE,verbose = FALSE)
  expect_no_error(ex <- ensemble_spartial(mod,mod2, x.var = "CLC3_312_mean_50km"))
  expect_true(is.Raster(ex))

  # Does limiting raster work?
  suppressMessages( expect_s4_class(limiting(mod, plot = FALSE), "SpatRaster") )

  # Get layer
  expect_s4_class(mod |> get_data(), "SpatRaster")

  # Expect data.frame
  expect_s3_class(mod$get_coefficients(), 'data.frame')

  # Expect formula
  expect_s3_class(mod$get_equation(), 'formula')

  skip_if_not_installed('stars')
  # Make a dummy projection with the same data
  future_dummy <- predictors
  terra::time(future_dummy) <- rep("2020-01-01", terra::nlyr(future_dummy)) |> as.Date()
  expect_no_error(
    scenario(mod,copy_model = TRUE) |> add_predictors(future_dummy) |> project()
  )
})

# ---- #
# Train a full distribution model with glmnet
test_that('Train a distribution model with glmnet', {

  skip_if_not_installed('glmnet')

  skip_on_cran()

  suppressWarnings( requireNamespace('glmnet', quietly = TRUE) )

  # Set to verbose
  options("ibis.setupmessages" = FALSE)

  # Load data
  # Background Raster
  background <- terra::rast(system.file('extdata/europegrid_50km.tif', package='ibis.iSDM',mustWork = TRUE))
  # Get test species
  virtual_points <- sf::st_read(system.file('extdata/input_data.gpkg', package='ibis.iSDM',mustWork = TRUE),'points',quiet = TRUE)
  virtual_range <- sf::st_read(system.file('extdata/input_data.gpkg', package='ibis.iSDM',mustWork = TRUE),'range',quiet = TRUE)
  # Get list of test predictors
  ll <- list.files(system.file('extdata/predictors/',package = 'ibis.iSDM',mustWork = TRUE),full.names = TRUE)
  # Load them as rasters
  predictors <- terra::rast(ll);names(predictors) <- tools::file_path_sans_ext(basename(ll))

  # Now set them one up step by step
  x <- distribution(background) |>
    add_biodiversity_poipo(virtual_points, field_occurrence = 'Observed', name = 'Virtual points') |>
    add_predictors(predictors, transform = 'none',derivates = 'none') |>
    engine_glmnet(alpha = 1)

  # Train the model
  suppressWarnings(
    mod <- train(x, "test", inference_only = FALSE, only_linear = TRUE,
                 varsel = "none", verbose = FALSE)
  )

  # Run a check (should work without errors at least)
  expect_no_error( suppressMessages( check(mod) ) )

  # Expect summary
  expect_s3_class(summary(mod), "data.frame")
  expect_s3_class(mod$show_duration(), "difftime")
  expect_equal(length(mod$show_rasters()), 1) # Now predictions found

  # --- #
  # Some checks
  expect_true("get_data" %in% names(mod))
  expect_true("plot" %in% names(mod))
  expect_true("summary" %in% names(mod))

  # Test some basic non-sense calculations
  tr <- threshold(mod)
  expect_type(tr$get_thresholdvalue(), "double")

  # Can we get a centroid from both objects
  expect_s3_class(mod$get_centroid(), "sf")
  expect_s3_class(tr$get_centroid(), "sf")

  # Partials and spartials
  expect_no_error(ex <- partial(mod, x.var = "CLC3_312_mean_50km"))
  expect_s3_class(ex, 'data.frame')

  # Spartial
  expect_no_error(ex <- spartial(mod, x.var = "CLC3_312_mean_50km"))
  expect_s4_class(ex, 'SpatRaster')

  pp <- priors(GLMNETPrior("CLC3_312_mean_50km",hyper = 1)) # Always reatin Forest
  suppressWarnings(
    suppressMessages( mod2 <- train(x |> add_priors(pp) |>
                                      engine_glmnet(alpha = 1),verbose = FALSE) )
  )
  expect_no_error(ex <- ensemble(mod, mod2))
  expect_s4_class(ex, "SpatRaster")

  # Do ensemble partials work?
  expect_no_error(ex <- ensemble_partial(mod,mod2, x.var = "CLC3_312_mean_50km"))
  expect_s3_class(ex, 'data.frame')

  # Do ensemble spartials work
  mod2 <- x |> add_priors(pp) |> train(only_linear = TRUE)
  expect_no_error(ex <- ensemble_spartial(mod,mod2, x.var = "bio01_mean_50km"))
  expect_true(is.Raster(ex))

  # Added here to tests as it is quick
  expect_no_error( partial_density(mod = mod, x.var = "elevation_mean_50km", df = FALSE))
  expect_s3_class( partial_density(mod = mod, x.var = "elevation_mean_50km", df = TRUE), "data.frame")

  # Does limiting raster work?
  expect_s4_class(limiting(mod, plot = FALSE), "SpatRaster")

  # Get layer
  expect_s4_class(mod |> get_data(), "SpatRaster")

  # ------- #
  # Create some mcps and collect data using some of the internal functions
  suppressMessages(
    suppressWarnings(
      m <- create_mcp(biod = mod$model,limits = list(mcp_buffer = 10))
    )
  )
  expect_true(inherits(m, "sf"))
  expect_equal(nrow(m), 1)

  p <- collect_occurrencepoints(mod$model,tosf = TRUE)
  expect_true(nrow(p)>0)

  # Get layer
  expect_s4_class(mod |> get_data(), "SpatRaster")

  # Expect formula
  expect_s3_class(mod$get_equation(), "formula")

  skip_if_not_installed('stars')
  # Make a dummy projection with the same data
  future_dummy <- predictors
  terra::time(future_dummy) <- rep("2020-01-01", terra::nlyr(future_dummy)) |> as.Date()
  expect_no_error(
    scenario(mod,copy_model = TRUE) |> add_predictors(future_dummy) |> project()
  )
})

# ---- #
# Train a full distribution model with bart
test_that('Train a distribution model with bart', {

  skip_if_not_installed('dbarts')

  skip_on_cran()

  suppressWarnings( requireNamespace('dbarts', quietly = TRUE) )

  # Set to verbose
  options("ibis.setupmessages" = FALSE)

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

  # Add pseudo absence points
  poa <- add_pseudoabsence(virtual_points,field_occurrence = "Observed", template =  background,
                           settings = pseudoabs_settings(method = "mcp"))

  # Now set them one up step by step
  x <- distribution(background) |>
    add_biodiversity_poipa(poa, field_occurrence = 'Observed', name = 'Virtual points') |>
    add_predictors(predictors, transform = 'none',derivates = 'none') |>
    engine_bart(iter = 100)

  # Train the model
  suppressWarnings(
    mod <- train(x, "test", inference_only = FALSE, only_linear = TRUE,
                 varsel = "none", verbose = FALSE)
  )

  # Run a check (should work without errors at least)
  expect_no_error( suppressMessages( check(mod) ) )

  # Expect summary
  expect_s3_class(summary(mod), "data.frame")
  expect_s3_class(mod$show_duration(), "difftime")
  expect_equal(length(mod$show_rasters()), 1) # Now predictions found

  # --- #
  # Some checks
  expect_true("get_data" %in% names(mod))
  expect_true("plot" %in% names(mod))
  expect_true("summary" %in% names(mod))

  # Test some basic non-sense calculations
  tr <- threshold(mod)
  expect_type(tr$get_thresholdvalue(), "double")

  # Can we get a centroid from both objects
  expect_s3_class(mod$get_centroid(), "sf")
  expect_s3_class(tr$get_centroid(), "sf")

  ex <- ensemble(mod, tr)
  expect_s4_class(ex, "SpatRaster")

  # Get layer
  expect_s4_class(mod |> get_data(), "SpatRaster")

  # Make a dummy projection with the same data
  future_dummy <- predictors
  terra::time(future_dummy) <- rep("2020-01-01", terra::nlyr(future_dummy)) |> as.Date()
  expect_no_error(
    scenario(mod,copy_model = TRUE) |> add_predictors(future_dummy) |> project()
  )
})

# ---- #
# Train a full distribution model with inlabru
test_that('Train a distribution model with inlabru', {

  skip_if_not_installed('inlabru')
  skip_if_not_installed('INLA')
  skip_if_not_installed('sn')

  skip_on_cran()

  suppressWarnings( requireNamespace('inlabru', quietly = TRUE) )

  # Set to verbose
  options("ibis.setupmessages" = FALSE)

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
    add_predictors(predictors, transform = 'none',derivates = 'none') |>
    engine_inlabru()

  # Train the model
  suppressWarnings(
    mod <- train(x, "test", inference_only = FALSE, only_linear = TRUE,
                 verbose = FALSE)
  )

  # Run a check (should work without errors at least)
  expect_no_error( suppressMessages( check(mod) ) )

  # Expect summary
  expect_s3_class(summary(mod), "data.frame")
  expect_s3_class(mod$show_duration(), "difftime")
  expect_equal(length(mod$show_rasters()), 1) # Now predictions found
  expect_s3_class(mod$settings, "Settings")

  # --- #
  # Some checks
  expect_true("get_data" %in% names(mod))
  expect_true("plot" %in% names(mod))
  expect_true("summary" %in% names(mod))

  # Test some basic non-sense calculations
  tr <- threshold(mod)
  expect_type(tr$get_thresholdvalue(), "double")

  # Can we get a centroid from both objects
  expect_s3_class(mod$get_centroid(), "sf")
  expect_s3_class(tr$get_centroid(), "sf")

  # Nor conventional partials work
  expect_no_error(ex <- partial(mod, x.var = "CLC3_312_mean_50km"))
  expect_s3_class(ex, 'data.frame')

  # Do spartials work
  expect_no_error(ex <- spartial(mod, x.var = "CLC3_312_mean_50km"))

  ex <- ensemble(mod, mod)
  expect_s4_class(ex, "SpatRaster")

  # Do ensemble partials work?
  expect_no_error(ex <- ensemble_partial(mod,mod, x.var = "CLC3_312_mean_50km"))
  expect_s3_class(ex, 'data.frame')

  # Do ensemble spartials work
  expect_no_error(ex <- ensemble_spartial(mod,mod, x.var = "CLC3_312_mean_50km"))
  expect_true(is.Raster(ex))

  # Get layer
  expect_s4_class(mod |> get_data(), "SpatRaster")

  # Expect data.frame
  expect_s3_class(mod$get_coefficients(), 'data.frame')

  # Expect formula
  expect_s3_class(mod$get_equation(), 'formula')

  # Make a dummy projection with the same data
  future_dummy <- predictors
  terra::time(future_dummy) <- rep("2020-01-01", terra::nlyr(future_dummy)) |> as.Date()
  expect_no_error(
    scenario(mod,copy_model = TRUE) |> add_predictors(future_dummy) |> project()
  )
})

# Tests for scampr
test_that('Train a distribution model with SCAMPR', {

  skip_if_not_installed('scampr')
  skip_if_not_installed('TMB')
  skip_on_cran()
  skip_on_ci()
  skip_on_covr()

  suppressWarnings( requireNamespace('scampr', quietly = TRUE) )

  # Set to verbose
  options("ibis.setupmessages" = FALSE)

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

  # Also generate some absence points
  poa <- virtual_points |> add_pseudoabsence(field_occurrence = 'Observed',template = background)

  # Now set them one up step by step
  x <- distribution(background) |>
    add_biodiversity_poipo(virtual_points, field_occurrence = 'Observed', name = 'Virtual points') |>
    add_predictors(predictors, transform = 'none',derivates = 'none') |>
    engine_scampr()
  expect_equal(x$get_engine(), "<SCAMPR>")

  # Train the model
  suppressWarnings(
    mod <- train(x |> add_latent_spatial(), "test", inference_only = FALSE, only_linear = TRUE,
                 verbose = FALSE)
  )

  # Run a check (should work without errors at least)
  expect_no_error( suppressMessages( check(mod) ) )

  # Expect summary
  expect_s3_class(summary(mod), "data.frame")
  expect_s3_class(mod$show_duration(), "difftime")
  expect_equal(length(mod$show_rasters()), 1) # Now predictions found
  expect_s3_class(mod$settings, "Settings")

  # --- #
  # Some checks
  expect_true("get_data" %in% names(mod))
  expect_true("plot" %in% names(mod))
  expect_true("summary" %in% names(mod))

  # Test some basic non-sense calculations
  tr <- threshold(mod)
  expect_type(tr$get_thresholdvalue(), "double")

  # Can we get a centroid from both objects
  expect_s3_class(mod$get_centroid(), "sf")
  expect_s3_class(tr$get_centroid(), "sf")

  # Nor conventional partials work
  expect_no_error(ex <- partial(mod, x.var = "CLC3_312_mean_50km"))
  expect_s3_class(ex, 'data.frame')

  # Do spartials work
  expect_no_error(ex <- spartial(mod, x.var = "CLC3_312_mean_50km"))

  # --- #
  # Also adding spatial effects
  # Train the model
  expect_no_error(
    suppressWarnings(
      mod2 <- train(x |> add_latent_spatial(method = "poly"), "test", inference_only = FALSE, only_linear = TRUE,
                    verbose = FALSE)
    )
  )

  ex <- ensemble(mod, mod2)
  expect_s4_class(ex, "SpatRaster")

  # Do ensemble partials work?
  expect_no_error(ex <- ensemble_partial(mod,mod2, x.var = "CLC3_312_mean_50km"))
  expect_s3_class(ex, 'data.frame')

  # Do ensemble spartials work
  expect_no_error(ex <- ensemble_spartial(mod,mod2, x.var = "CLC3_312_mean_50km"))
  expect_true(is.Raster(ex))

  # Get layer
  expect_s4_class(mod |> get_data(), "SpatRaster")

  # Expect data.frame
  expect_s3_class(mod$get_coefficients(), 'data.frame')
  expect_s3_class(mod2$get_coefficients(), 'data.frame')
  expect_gt(nrow(mod$get_coefficients()),0)

  # Expect formula
  expect_s3_class(mod$get_equation(), 'formula')

  # Get convergence check variables
  expect_type(mod$has_converged(), 'integer')

  suppressWarnings(
    expect_vector(mod$get_residuals())
  )

  skip_if_not_installed('stars')
  # Make a dummy projection with the same data
  future_dummy <- predictors
  terra::time(future_dummy) <- rep("2020-01-01", terra::nlyr(future_dummy)) |> as.Date()
  expect_no_error(
    scenario(mod,copy_model = TRUE) |> add_predictors(future_dummy) |> project()
  )
})


# TODO: Engine stan to be tested
