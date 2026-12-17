# First check that offsets work
test_that('Load ranges and add them to distribution object', {

  # Igraph should be by default installed, but check
  skip_if_not_installed('igraph')
  suppressWarnings( requireNamespace("igraph", quietly = TRUE) )
  suppressWarnings( requireNamespace("terra", quietly = TRUE) )

  # Set to verbose
  options("ibis.setupmessages" = FALSE)

  # --- #
  # Load data
  # Background Raster
  background <- terra::rast(system.file('extdata/europegrid_50km.tif', package='ibis.iSDM',mustWork = TRUE))
  # Get test species
  virtual_points <- sf::st_read(system.file('extdata/input_data.gpkg', package='ibis.iSDM',mustWork = TRUE),'points',quiet = TRUE)
  virtual_range <- sf::st_read(system.file('extdata/input_data.gpkg', package='ibis.iSDM',mustWork = TRUE),'range',quiet = TRUE)
  # Get list of test predictors
  ll <- list.files(system.file('extdata/predictors/', package = 'ibis.iSDM', mustWork = TRUE),full.names = TRUE)
  # Load them as rasters
  predictors <- terra::rast(ll);names(predictors) <- tools::file_path_sans_ext(basename(ll))

  # Now set them one up step by step
  x <- distribution(background)
  # This will raise a warning since projection is different
  expect_no_error(
    suppressMessages(
      x |> add_predictor_range(virtual_range, method = 'distance')
    )
  )

  # Try and add a range as raster
  virtual_range_ras <- terra::rasterize(virtual_range, background)
  expect_type(virtual_range_ras, 'S4')
  expect_s4_class(virtual_range_ras, 'SpatRaster')

  # Add the rasterized range
  suppressWarnings( y <- x |> add_predictor_range(virtual_range_ras) )
  expect_vector(y$get_predictor_names(),'precomputed_range')

  # Artificially aggregate the range
  virtual_range_ras <- terra::aggregate(virtual_range_ras, 5)
  suppressWarnings( expect_s3_class( x |> add_predictor_range(virtual_range_ras), class = "BiodiversityDistribution" ) )

  # --------- #
  # Add offsets
  suppressMessages( y <- x |> add_offset_bias(layer = predictors$hmi_mean_50km) )
  expect_equal(y$get_offset(), "hmi_mean_50km")

  suppressMessages( y <- x |> add_offset(layer = virtual_range) )
  expect_s4_class(y$offset, "SpatRaster")

  suppressWarnings(
    y <- x |> add_offset_elevation(elev = predictors$elevation_mean_50km,pref = c(100,800))
  )
  expect_s4_class(y$offset, "SpatRaster")
  # --------- #

  # --------- #
  # Build a full model with various elements
  suppressWarnings(
    x <- distribution(background) |>
      add_predictors(predictors) |>
      add_biodiversity_poipo(virtual_points,field_occurrence = "Observed") |>
      add_offset_range(virtual_range,distance_function = "linear",distance_max = 300,
                       distance_clip = TRUE) |>
      add_offset_elevation(elev = predictors$elevation_mean_50km,pref = c(100,800)) |>
      add_offset_bias(layer = predictors$hmi_mean_50km) |>
      engine_glm()
  )
  expect_length(x$get_offset(), 3)

  # Train
  suppressWarnings(
    fit <- train(x,only_linear = T)
  )
  expect_s4_class(fit$get_data(), "SpatRaster")
  expect_true(fit$has_offset())
  # --------- #

})

test_that('Point offsets match the kept points and has_offset() works', {
  options(ibis.setupmessages = FALSE)
  d <- ibis_test_data(c("bio01_mean_50km", "bio19_mean_50km", "CLC3_312_mean_50km"))
  predictors <- d$predictors
  # Presence-absence dataset where the first point has missing covariates
  pa <- d$virtual_points[1:100, ]
  pa$Observed <- rep(c(0, 1), 50)
  # 3x3 block, as single NA cells are filled from neighbours on extraction
  cell <- terra::cellFromXY(predictors, sf::st_coordinates(pa)[1, , drop = FALSE])
  v <- rep(1, terra::ncell(predictors))
  v[terra::adjacent(predictors, cell, directions = "queen", include = TRUE)] <- NA
  pred <- terra::mask(predictors, terra::setValues(predictors[[1]], v))
  ofs <- predictors$bio19_mean_50km / 1000

  x <- distribution(d$background) |>
    add_biodiversity_poipa(pa, field_occurrence = 'Observed') |>
    add_predictors(pred) |>
    engine_glm()

  suppressWarnings(suppressMessages(
    fit <- train(x |> add_offset(layer = ofs), inference_only = TRUE, verbose = FALSE)
  ))
  bd <- fit$model$biodiversity[[1]]
  expect_equal(nrow(bd$observations), 99)
  expected <- terra::extract(fit$model$offset_object, cbind(bd$observations$x, bd$observations$y))[, 1]
  expect_equal(bd$offset$spatial_offset, expected)
  expect_true(fit$has_offset())

  suppressWarnings(suppressMessages(fit <- train(x, inference_only = TRUE, verbose = FALSE)))
  expect_false(fit$has_offset())
})

test_that('Predictions are turned into offsets on the link scale', {
  r <- terra::rast(nrows = 2, ncols = 2, vals = 1)
  pred <- c(r * 20, r * 5); names(pred) <- c("mean", "se")
  model <- list(offset = new_waiver(), background = r)

  m <- add_prediction_offset(model, pred, "poisson")
  expect_equal(names(m$offset_object), "spatial_offset")
  expect_equal(terra::values(m$offset_object)[, 1], rep(log(20), 4))
  expect_equal(m$offset$spatial_offset, rep(log(20), 4))
  # Added to an existing offset
  m2 <- add_prediction_offset(m, pred, "poisson")
  expect_equal(m2$offset$spatial_offset, rep(2 * log(20), 4))

  pred[["mean"]] <- r * 0.3
  m <- add_prediction_offset(model, pred, "binomial")
  expect_equal(m$offset$spatial_offset, rep(stats::qlogis(0.3), 4))
  # Clamped away from 0
  pred[["mean"]] <- r * 0
  expect_true(all(is.finite(add_prediction_offset(model, pred, "poisson")$offset$spatial_offset)))

  # Integrated GLM fit with offset integration
  options(ibis.setupmessages = FALSE)
  d <- ibis_test_data(c("bio01_mean_50km", "bio19_mean_50km", "CLC3_312_mean_50km"))
  x <- distribution(d$background) |>
    add_biodiversity_poipo(d$virtual_points[1:100, ], field_occurrence = 'Observed', name = 'A') |>
    add_biodiversity_poipo(d$virtual_points[101:200, ], field_occurrence = 'Observed', name = 'B') |>
    add_predictors(d$predictors) |>
    engine_glm()
  suppressWarnings(suppressMessages(
    fit <- train(x, method_integration = "offset", inference_only = TRUE, verbose = FALSE)
  ))
  expect_true(fit$has_offset())
})
