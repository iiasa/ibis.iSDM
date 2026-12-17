# Tests for scenarios, projections and constraints.
# The stars predictors and the fitted model are created once per file run and
# shared by the tests below; tests must not modify them in place.
.sc_cache <- new.env(parent = emptyenv())

# Present and future predictors (every 10th of 86 time steps)
scenario_test_data <- function(){
  if(is.null(.sc_cache$data)){
    ll <- list.files(system.file('extdata/predictors_presfuture/', package = 'ibis.iSDM', mustWork = TRUE),
                     full.names = TRUE)
    suppressWarnings(
      pred_future <- stars::read_stars(ll) |> dplyr::slice('Time', seq(1, 86, by = 10))
    )
    sf::st_crs(pred_future) <- sf::st_crs(4326)
    pred_current <- stars_to_raster(pred_future, 1)[[1]]
    names(pred_current) <- names(pred_future)
    .sc_cache$data <- list(
      background = terra::rast(system.file('extdata/europegrid_50km.tif', package='ibis.iSDM',mustWork = TRUE)),
      virtual_points = sf::st_read(system.file('extdata/input_data.gpkg', package='ibis.iSDM',mustWork = TRUE),'points',quiet = TRUE),
      virtual_range = sf::st_read(system.file('extdata/input_data.gpkg', package='ibis.iSDM',mustWork = TRUE),'range',quiet = TRUE),
      pred_future = pred_future, pred_current = pred_current,
      pf4 = dplyr::slice(pred_future, 'Time', 1:4), # Fewer steps for speed
      times = stars::st_get_dimension_values(pred_future, 3)
    )
  }
  .sc_cache$data
}

# Presence/pseudo-absence GLM on the current predictors with a threshold
scenario_test_fit <- function(){
  if(is.null(.sc_cache$fit)){
    d <- scenario_test_data()
    op <- options("ibis.setupmessages" = FALSE, "ibis.seed" = 1234)
    on.exit(options(op), add = TRUE)
    set.seed(1234)
    ab <- pseudoabs_settings(nrpoints = 1000, min_ratio = 1, method = "random")
    pa <- add_pseudoabsence(d$virtual_points, field_occurrence = 'Observed', template = d$background, settings = ab)
    .sc_cache$fit <- distribution(d$background) |>
      add_biodiversity_poipa(pa, field_occurrence = 'Observed', name = 'Virtual points') |>
      add_predictors(d$pred_current, transform = 'scale') |>
      engine_glm() |>
      train("test", inference_only = FALSE, verbose = FALSE) |>
      threshold(method = "perc", value = .3)
  }
  .sc_cache$fit
}

# Sum of projected suitability per time step
.suit_sums <- function(mod) apply(mod$get_data()[['suitability']], 3, sum, na.rm = TRUE)

test_that('Testing data prep functions for spatial-temporal data in stars', {

  skip_if_not_installed('geosphere')
  skip_if_not_installed('cubelyr')
  skip_if_not_installed('lwgeom')

  suppressWarnings( requireNamespace('stars', quietly = TRUE) )
  suppressWarnings( requireNamespace('cubelyr', quietly = TRUE) )

  options("ibis.setupmessages" = FALSE) # Be less chatty

  pred_future <- scenario_test_data()$pred_future
  expect_true(is.stars(pred_future))

  # Do some aggregations
  new <- st_reduce(pred_future, c("primf","primn"), newname = "combined",fun = "sum")
  expect_true("combined" %in% names(new))
  expect_false("primn" %in% names(new))

  old_parallel <- getOption("ibis.runparallel", default = FALSE)
  on.exit({
    future::plan(future::sequential)
    foreach::registerDoSEQ()
    options("ibis.runparallel" = old_parallel)
  }, add = TRUE)
  options("ibis.runparallel" = FALSE)
  doFuture::registerDoFuture()
  future::plan(future::sequential)
  expect_true(foreach::getDoParRegistered())
  expect_no_error(st_reduce(pred_future, c("primf","primn"), newname = "combined",fun = "sum"))

  # Other aggregation methods
  expect_no_error(st_reduce(pred_future, c("primf","primn"), newname = "combined",fun = "mean") )
  expect_no_error(st_reduce(pred_future, c("primf","primn"), newname = "combined",fun = "multiply") )
  expect_no_error(st_reduce(pred_future, c("primf","primn"), newname = "combined",fun = "divide") )
  expect_no_error(st_reduce(pred_future, c("primf","primn"), newname = "combined",fun = "subtract") )
  expect_no_error(st_reduce(pred_future, c("primf","primn"), newname = "combined",
                            fun = "weighted.mean", weights = c("bio01","bio01")) ) # Weight by different layer

  # Stars to raster check
  expect_type(stars_to_raster(pred_future,which = 1), "list")
  # Also try the inverse
  o <- stars_to_raster(pred_future,which = 1)[[1]]
  expect_s4_class(o, "SpatRaster")
  o <- o |> raster_to_stars()
  expect_s3_class(o, "stars")
  expect_length(o, 9)
  expect_true(all(names(pred_future) %in% names(o)))

  # Add a new raster to stars object
  o <- stars_to_raster(pred_future,which = 1)[[1]]['bio01']
  suppressMessages(
    expect_length(st_add_raster(pred_future, o),10)
  )

  # Summarize a single variable
  expect_s3_class(
    summarise_projection(pred_future[1],fun = "mean"),
    "data.frame"
  )

  # Make a simple interpolation
  expect_no_error(
    new <- interpolate_gaps(pred_future, date_interpolation = "annual")
  )
  expect_length(new, 9)
  expect_length(stars::st_get_dimension_values(new, "time"), 81)

  # --- #
  # Make transformations
  test <- pred_future[1]
  expect_no_error(tt <- predictor_transform(test, option = 'scale'))
  expect_length(tt, 1)
  expect_no_error(tt <- predictor_transform(test, option = 'norm'))
  expect_length(tt, 1)
  expect_lte(max(tt[[1]], na.rm = TRUE), 1)
  expect_no_error(tt <- predictor_transform(test, option = 'windsor'))
  expect_length(tt, 1)
  expect_no_error(tt <- predictor_transform(test, option = 'percentile'))
  expect_length(tt, 1)

  # --- #
  # Create derivates of stars data for testing
  test <- pred_future[1]
  expect_length(test, 1)
  # Nothing
  expect_no_error(new <- predictor_derivate(test, option = "none"))
  expect_length(new, 1); expect_true(utils::hasName(new,"bio01"))
  # Quadratic transform
  expect_no_error(new <- predictor_derivate(test, option = "quad"))
  expect_length(new, 2); expect_true(utils::hasName(new,"bio01"))
  # Hinge transform
  expect_no_error(new <- predictor_derivate(test, option = "hinge", nknots = 4))
  expect_length(new, 5); expect_true(utils::hasName(new,"bio01"))
  # Threshold transform
  expect_no_error(new <- predictor_derivate(test, option = "thresh",nknots = 4))
  expect_length(new, 4);expect_true(utils::hasName(new,"bio01"))
  # Binning
  expect_no_error(new <- predictor_derivate(test, option = "bin",nknots = 4))
  expect_length(new, 2);expect_true(utils::hasName(new,"bio01"))
  # Interaction
  test <- pred_future[1:2]
  expect_length(test, 2)
  expect_error(new <- predictor_derivate(test, option = "interaction"))
  expect_no_error(new <- predictor_derivate(test, option = "interaction", int_variables = names(test)))
  expect_length(new, 3)
  expect_true(utils::hasName(new,"bio01"));expect_true(utils::hasName(new,"bio12"))

  # --- #
  # Create threshold
  expect_no_error(
    tr <- stars_to_raster(pred_future,1)[[1]] |>
      terra::subset("crops") |>
      threshold(method = "fixed",value = 100)
  )
  names(tr) <- "threshold"
  # Apply minimum size filter
  expect_no_error( st_minsize(tr, 2, unit = "pixel") )
  expect_no_error( st_minsize(tr, 2000, unit = "km2") )

  # Replicate
  # st_rep(pred_future[1], stars::st_dimensions(pred_future[1]), "Time")

})

# Test scenario creation and constraints
test_that('Scenarios and constraints', {

  skip_if_not_installed('geosphere')
  skip_if_not_installed('cubelyr')
  skip_if_not_installed('lwgeom')

  skip_on_cran()

  suppressWarnings( requireNamespace('igraph', quietly = TRUE) )
  suppressWarnings( requireNamespace('stars', quietly = TRUE) )
  suppressWarnings( requireNamespace('geosphere', quietly = TRUE) )
  suppressWarnings( requireNamespace('cubelyr', quietly = TRUE) )

  options("ibis.setupmessages" = FALSE) # Be less chatty

  # Present and future predictors (pred_current is the first time step)
  d <- scenario_test_data()
  virtual_range <- d$virtual_range
  pred_future <- d$pred_future
  pred_current <- d$pred_current
  expect_true(is.stars(pred_future))

  # Also test the reverse
  test <- raster_to_stars(pred_current)
  expect_length(test, 9)
  expect_equal(names(test), names(pred_current))
  expect_length(stars::st_get_dimension_values(test,"time"), 1)

  # Basic validity checks
  expect_length(pred_future, 9)
  expect_s3_class(pred_future, "stars")
  names(pred_future) <- names(pred_current) # Ensure that the names are identical, which is necessary for the projections

  # --------------- #
  # Fitted GLM with a threshold (shared with the tests below)
  fit <- scenario_test_fit()

  # Expect summary
  expect_s3_class(summary(fit), "data.frame")
  expect_s3_class(fit$show_duration(), "difftime")
  expect_equal(length(fit$show_rasters()), 2) # Should have prediction and threshold
  expect_s3_class(fit$get_equation(), "formula")

  # -- #
  expect_gt(fit$get_thresholdvalue(), 0)
  expect_s3_class(fit$settings, "Settings")
  expect_type(fit$model, "list")
  expect_length(fit$get_resolution(), 2)
  # --------------- #

  ## Now Create scenario objects ##
  sc <- scenario(fit)
  expect_s3_class(sc$get_data(), "Waiver")
  expect_type(sc$modelobject, "character")
  suppressMessages( sc <- scenario(fit, copy_model = TRUE) )
  expect_s3_class(sc$get_model(),"DistributionModel")# Model correctly inherited?
  expect_equal(sc$modelid, fit$model$id)

  # Add limits
  sc <- scenario(fit, limits = classify(pred_current$crops, c(0, 100, 300, 500)))
  expect_s3_class(sc$get_limits(), "sf")
  sc$rm_limits()
  expect_null(sc$get_limits())

  # Add covariates in various transformations
  sc <- scenario(fit, copy_model = TRUE) # Copy model here over for the test
  x <- sc |> add_predictors(pred_future, transform = "none")
  expect_length(x$get_predictor_names(), 9)
  suppressWarnings(
    x <- sc |> add_predictors(pred_future, transform = "scale")
  )
  expect_length(x$get_predictor_names(), 9)
  # Error as we used a different transform earlier
  expect_error( x <- sc |> add_predictors(pred_future, transform = "norm") )

  expect_equal(x$get_predictor_names(), names(pred_current))
  expect_length(x$get_timeperiod(), 2)
  expect_gt(x$get_timeperiod()[2],2050) # This might fail if I try to reformat the date
  #  Check that predictors are right
  expect_s3_class(x$get_predictors()$get_data(), "stars")
  expect_s3_class(x$get_predictors()$get_data(df = TRUE), "data.frame")

  expect_length(x$get_predictor_names(), 9)
  invisible( x$rm_predictors() )
  expect_length(x$get_predictor_names(), 0) # Properly inherited?

  # Try and add current raster Layers for the projection
  obj <- terra::deepcopy(pred_current) # set.crs() works in place; keep the shared data unchanged
  # Set some Z values and correct projection
  terra::time(obj) <- rep(as.Date("2015-01-01"), terra::nlyr(obj))
  terra::set.crs(obj, terra::crs( "+proj=longlat +datum=WGS84") )
  expect_false(is.na( terra::crs(obj) ))

  x <- sc |> add_predictors(obj, transform = "none")
  expect_length(x$get_predictor_names(), 9)
  expect_equal(x$get_predictor_names(), names(obj))
  expect_lte(as.numeric( diff(x$get_timeperiod()) ), 1)
  # Test train
  mod <- x |> project()
  expect_s3_class(mod$get_data(), "stars")

  # Apply a mask
  expect_no_error( mod$mask(virtual_range) )
  mod <- x |> project() # Project anew

  # Calculate centroids
  expect_s3_class(mod$get_centroid(), "sf")

  # Apply a manual threshold and check that works
  mod <- threshold(mod, tr = .5)
  expect_true("threshold" %in% names(get_data(mod)))

  # Calculate centroid on threshold
  expect_s3_class(mod$get_centroid(), "sf")
  expect_true(nrow(mod$get_centroid(patch=TRUE))>1)

  # Also check that it works with single SpatRaster layers
  x <- sc |> add_predictors(obj[[5]], transform = "none")
  expect_length(x$get_predictor_names(), 1)
  # Test train (should be an error as predictors are missing)
  expect_error( mod <- x |> project() )

  # Apply some transformations
  expect_error( x <- sc |> add_predictors(obj, transform = "norm") )
  # This uses the correct transformation
  expect_no_error(
    suppressWarnings(
      x <- sc |> add_predictors(obj, transform = "scale")
      )
  )
  expect_length(x$get_predictor_names(), 9)

  # Predict
  mod <- x |> project()
  # Get layer
  expect_s3_class(mod$get_data(), "stars")
  expect_s3_class(mod |> get_data(), "stars")

  # Make a first projection
  expect_no_error(
    mod <- sc |> add_predictors(pred_future) |> project()
  )
  suppressPackageStartupMessages(
    suppressWarnings( expect_s3_class(summary(mod), "data.frame") )
  )
  invisible(
    suppressWarnings( expect_s3_class(mod$calc_scenarios_slope(plot = FALSE), "stars") )
  )
  expect_length(mod$get_predictors()$get_time(), 9)

  # These will throw errors as we haven't added thresholds
  expect_error(mod$plot_relative_change())
  expect_error(mod$summary_beforeafter())

  # Now add threshold
  expect_no_error(
    mod <- sc |> add_predictors(pred_future) |> threshold() |> project()
  )
  expect_s3_class(mod$summary_beforeafter(), "data.frame")
  expect_true(inherits(mod$plot_relative_change(plot=FALSE), "SpatRaster"))

  # identical
  expect_equal(as.numeric(mod$get_threshold()), fit$get_thresholdvalue())
  expect_invisible(mod$verify())

  # Reapply a different threshold and check that works
  mod <- threshold(mod, tr = .25)
  expect_equal(as.numeric(mod$get_threshold()), .25)

  # ----------- #
  # Finally add the various constraints
  # (The unconstrained projection and its summary_beforeafter() are checked above)
  mod <- sc |> add_predictors(pred_future) |> threshold()
  expect_invisible(mod$verify())

  # Boundary constraint
  mod1 <- mod |> add_constraint_boundary(virtual_range) |> project()
  expect_type(mod1$get_constraints(), "list")
  mod1b <- mod |> add_constraint(method = "boundary", layer = virtual_range)   # Generic constraint
  expect_type(mod1b$get_constraints(), "list")
  expect_equal(names(mod1$get_constraints()), names(mod1b$get_constraints()))

  # Dispersal simple
  expect_error(mod |> add_constraint_dispersal(method = "sdd_nexpkernel"))
  mod2 <- mod |> add_constraint_dispersal(method = "sdd_nexpkernel", value = 2e4) |> project()
  expect_type(mod2$get_constraints(), "list")
  # Add two constraints
  mod2b <- mod |> add_constraint_dispersal(method = "sdd_nexpkernel", value = 2e4) |>
    add_constraint_boundary(virtual_range) |> project()
  expect_type(mod2b$get_constraints(), "list")
  expect_length(mod2b$get_constraints(), 2)

  # Adaptability constrain
  mod3 <- mod |> add_constraint_adaptability(method = 'fixedlimit',
                                             names = "bio01",
                                             approach = "hinge",
                                             value_min = 0, value_max = 15)
  expect_type(mod3$get_constraints(), "list")
  expect_length(mod3$get_constraints(), 1)

  # Connectivity stuff
  res <- pred_current$urban
  mod2 <- mod |> add_constraint_connectivity(method = "resistance", resistance = res)
  expect_equal(names(mod2$get_constraints()), "connectivity")
  expect_true(is.Raster(mod2$get_constraints()$connectivity$params$resistance))

  # Minimum size constraint
  mod3 <- mod |> threshold(value = .2) |>
    add_constraint_minsize(value = 4, unit = "pixel") |> project()
  expect_equal(names(mod3$get_constraints()), "min_size")
  expect_s3_class( mod3$get_data()['threshold'], "stars")

  # Threshold constraint
  expect_no_error(
    mod4 <- mod |> threshold(value = .2) |> add_constraint_threshold() |> project()
  )
  expect_equal(names(mod4$get_constraints()), "threshold")

  # Stabilization is tested in 'project(stabilize = TRUE) ...' below

  # --- #
  # Run ensemble calculations
  expect_no_error( ens <- ensemble(mod3, mod4, method = "mean", layer = "suitability") )
  expect_s3_class(ens, "stars")

})

# ---- #
# Regression tests for scenario projections and constraints
scenario_test_setup <- function() c(scenario_test_data(), list(fit = scenario_test_fit()))

test_that("summarise_change reports km2 cell areas as ha and percent change relative to current range", {
  skip_if_not_installed('geosphere')
  r <- terra::rast(nrows = 10, ncols = 10, xmin = 4e6, xmax = 4.1e6, ymin = 3e6, ymax = 3.1e6, crs = "EPSG:3035")
  cur <- terra::init(r, 0); cur[1:25] <- 1
  fut <- terra::init(r, 0); fut[11:40] <- 1
  s <- c(cur, fut)
  terra::time(s) <- as.Date(c("2020-01-01", "2050-01-01"))
  st <- stars::st_as_stars(s); names(st) <- "threshold"
  out <- suppressWarnings( summarise_change(st) )
  val <- stats::setNames(out$value, out$category)
  # 10 x 10 km cells = 100 km2 = 1e4 ha
  expect_equal(val[["Current range"]], 25 * 1e4, tolerance = 1e-3)
  expect_equal(val[["Future range"]], 30 * 1e4, tolerance = 1e-3)
  expect_equal(out$unit[out$category == "Current range"], "ha")
  expect_equal(val[["Percent change"]], 20, tolerance = 1e-3)
})

test_that("project() picks the time-series zone and resistance layer of each step", {
  skip_on_cran()
  skip_if_not_installed('cubelyr')
  s <- scenario_test_setup()
  sc <- scenario(s$fit, copy_model = TRUE) |> add_predictors(s$pf4)
  times <- s$times[1:4]
  odd <- seq_along(times) %% 2 == 1
  tmpl <- s$pred_current[[1]]

  # Zone: odd steps allowed everywhere, even steps nowhere
  zone <- terra::rast(lapply(odd, function(o) terra::init(tmpl, ifelse(o, 1, NA_real_))))
  terra::time(zone) <- times
  mod <- sc |> add_constraint_boundary(zone, method = "zone") |> project()
  sums <- .suit_sums(mod)
  expect_true(all(sums[odd] > 0))
  expect_true(all(sums[!odd] == 0))

  # Resistance: 1 (full resistance) on even steps removes all suitability
  res <- terra::rast(lapply(odd, function(o) terra::init(tmpl, ifelse(o, 0, 1))))
  terra::time(res) <- times
  mod <- sc |> add_constraint_connectivity(method = "resistance", resistance = res) |> project()
  sums <- .suit_sums(mod)
  expect_true(all(sums[odd] > 0))
  expect_true(all(sums[!odd] == 0))
})

test_that("boundary, zone and hardbarrier constraints treat 0/1 rasters as binary masks", {
  skip_on_cran()
  skip_if_not_installed('cubelyr')
  s <- scenario_test_setup()
  sc <- scenario(s$fit, copy_model = TRUE) |> add_predictors(s$pf4)
  # 1 west of 10 degrees East, 0 elsewhere
  bd <- (terra::init(s$pred_current[[1]], "x") < 10) * 1

  x <- sc |> add_constraint_boundary(bd)
  layer <- x$get_constraints()$boundary$params$layer
  expect_true(all(is.na(terra::values(layer)[terra::values(bd) == 0])))

  for(m in list(x, sc |> add_constraint_boundary(bd, method = "zone"))){
    df <- as.data.frame(project(m)$get_data()['suitability'])
    inside <- df$x < 10
    expect_true(all(df$suitability[!inside] == 0, na.rm = TRUE))
    expect_gt(sum(df$suitability[inside], na.rm = TRUE), 0)
  }

  # Hard barriers must be binary
  expect_error(sc |> add_constraint_connectivity(method = "hardbarrier", resistance = s$pred_current$bio01))
})

test_that("add_constraint_MigClim works with default arguments", {
  skip_on_cran()
  skip_if_not_installed("MigClim")
  s <- scenario_test_setup()
  sc <- scenario(s$fit, copy_model = TRUE) |> add_predictors(s$pred_future)
  expect_no_error(x <- add_constraint_MigClim(sc))
  expect_equal(x$get_constraints()$dispersal$method, "MigClim")
})

test_that("simulate_population_steps runs with and without initial population", {
  skip_on_cran()
  skip_if_not_installed("steps")
  skip_if_not_installed("raster")
  s <- scenario_test_setup()
  sc <- scenario(s$fit, copy_model = TRUE) |> add_predictors(s$pf4)
  vr <- matrix(c(0.0, 0.5, 0.75,
                 0.5, 0.2, 0.0,
                 0.0, 0.5, 0.9), nrow = 3, ncol = 3, byrow = TRUE)
  colnames(vr) <- rownames(vr) <- c('juvenile', 'subadult', 'adult')
  init <- terra::mask(rep(terra::init(s$pred_current[[1]], 10), 3), s$pred_current[[1]])
  names(init) <- colnames(vr)

  expect_no_error(x <- sc |> simulate_population_steps(vital_rates = vr, initial = init))
  suppressWarnings( mod <- project(x) )
  expect_true("population" %in% names(mod$get_data()))

  suppressWarnings( mod <- sc |> simulate_population_steps(vital_rates = vr) |> project() )
  expect_true("population" %in% names(mod$get_data()))
})

test_that("project() projects each time slice of the scenario predictors", {
  skip_on_cran()
  skip_if_not_installed('cubelyr')
  s <- scenario_test_setup()
  sc <- scenario(s$fit, copy_model = TRUE) |> add_predictors(s$pf4)
  mod <- sc |> project()
  suit <- mod$get_data()[['suitability']]
  expect_equal(unname(dim(suit)[3]), 4)
  expect_equal(as.Date(stars::st_get_dimension_values(mod$get_data(), 3)), s$times[1:4])

  preds <- sc$get_predictors()$get_data()
  for(k in c(1, 4)){
    env <- stars_to_raster(preds, k)[[1]]
    ref <- project(s$fit, env = env)
    ref <- terra::as.data.frame(ref, xy = TRUE, na.rm = TRUE)
    got <- as.data.frame(mod$get_data()['suitability'][,,,k])
    got <- merge(ref, got, by = c("x", "y"))
    expect_equal(nrow(got), nrow(ref))
    expect_equal(got$suitability, got[[3]], tolerance = 1e-6)
  }
  expect_false(isTRUE(all.equal(suit[,,1], suit[,,4])))
})

test_that("project(stabilize = TRUE) keeps short series and thresholds the smoothed suitability", {
  skip_on_cran()
  skip_if_not_installed('cubelyr')
  s <- scenario_test_setup()
  sc <- scenario(s$fit, copy_model = TRUE)

  # Fewer than 8 steps: loess cannot be fitted, so values stay as projected
  sc4 <- sc |> add_predictors(s$pf4) |> threshold()
  ref <- project(sc4)$get_data()[['suitability']]
  got <- project(sc4, stabilize = TRUE)$get_data()[['suitability']]
  expect_false(all(is.na(got)))
  expect_equal(got, ref)

  # Enough steps: thresholds are recalculated on the smoothed suitability
  mod <- sc |> add_predictors(s$pred_future) |> threshold() |> project(stabilize = TRUE)
  expect_invisible(mod$verify())
  su <- mod$get_data()[['suitability']]
  th <- mod$get_data()[['threshold']]
  ok <- !is.na(su) & !is.na(th)
  expect_true(any(ok))
  expect_true(all(th[ok] == (su[ok] >= s$fit$get_thresholdvalue())))
})

test_that("scenario predictors reuse the training state subset to the supplied variables", {
  skip_on_cran()
  s <- scenario_test_setup()
  sc <- scenario(s$fit, copy_model = TRUE)
  # The saved state covers all 9 variables, the scenario supplies 2
  expect_no_error(
    suppressWarnings( x <- sc |> add_predictors(s$pred_future[1:2], transform = "scale") )
  )
  expect_equal(x$get_predictor_names(), names(s$pred_future)[1:2])
})
