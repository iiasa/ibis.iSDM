# Example data shipped with the package (about 0.1 s to load, so it is not cached).
# `vars` optionally selects predictor layers.
ibis_test_data <- function(vars = NULL){
  gpkg <- system.file('extdata/input_data.gpkg', package = 'ibis.iSDM', mustWork = TRUE)
  ll <- list.files(system.file('extdata/predictors/', package = 'ibis.iSDM', mustWork = TRUE), full.names = TRUE)
  predictors <- terra::rast(ll); names(predictors) <- tools::file_path_sans_ext(basename(ll))
  if(!is.null(vars)) predictors <- predictors[[vars]]
  list(
    background = terra::rast(system.file('extdata/europegrid_50km.tif', package = 'ibis.iSDM', mustWork = TRUE)),
    virtual_points = sf::st_read(gpkg, 'points', quiet = TRUE),
    virtual_range = sf::st_read(gpkg, 'range', quiet = TRUE),
    predictors = predictors
  )
}
