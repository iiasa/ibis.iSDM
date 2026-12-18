#' Add a control to a BiodiversityModel object to control biases
#'
#' @description Sampling and other biases are pervasive drivers of the spatial
#' location of biodiversity datasets. While the integration of other, presumably
#' less biased data can be one way of controlling for sampling biases, another
#' way is to control directly for the bias in the model. Currently supported
#' methods are:
#'
#' * \code{"partial"} - An approach described by Warton et al. (2013) to
#' control the biases in a model, by including a specified variable ("layer") in
#' the model, but "partialling" it out during the projection phase. Specifically
#' the variable is set to a specified value ("bias_value"), which is by default
#' the minimum value observed across the background.
#' * \code{"thinning"} - The bias variable is treated as a thinning (observation)
#' process that only affects presence-only data, following Fithian et al. (2015).
#' The variable is estimated as part of the linear predictor of presence-only
#' datasets only, while for all other datasets (e.g. presence-absence) it is
#' excluded. In engines that fit datasets jointly with shared coefficients
#' (\code{engine_inla}, \code{engine_inlabru}, \code{engine_stan},
#' \code{engine_scampr}) the bias coefficient is thus informed only by the
#' presence-only data. During projection the variable is set to \code{bias_value}
#' (Default: \code{0}, i.e. the bias term is removed).
#' * \code{"offset"} - Dummy
#' method that points to the [`add_offset_bias()`] functionality (see note).
#' Makes use of offsets to factor out a specified bias variable.
#' * \code{"proximity"} - Use the proximity or distance between points as a weight
#' in the model. This option effectively places greater weight on points farther
#' away. *Note:* In the best case this can control for spatial bias and
#' aggregation, in the worst case it can place a lot of emphasis on points that
#' likely outliers or misidentification (in terms of species).
#'
#' See also details for some explanations.
#'
#' @param x [distribution()] (i.e. [`BiodiversityDistribution-class`]) object.
#' @param layer A [`sf`] or [`SpatRaster`] object with the range for the target
#' feature. Specify a variable that is not already added to \code{"x"} to
#' avoid issues with duplications.
#' @param method A [`character`] vector describing the method used for bias
#' control. Available options are \code{"partial"} (Default), \code{"thinning"},
#' \code{"offset"} or \code{"proximity"}.
#' @param bias_value A [`numeric`] with a value for \code{"layer"}. Specifying a
#' [`numeric`] value here sets \code{layer} to the target value during
#' projection. By default the value is set to the minimum value found in the
#' layer for method \code{"partial"} and to \code{0} for method \code{"thinning"}
#' (Default: \code{NULL}).
#' @param maxdist A [`numeric`] giving the maximum distance if method
#' \code{"proximity"} is used. If unset it uses by default the distance to the
#' centroid of a minimum convex polygon encircling all points.
#' @param alpha A [`numeric`] given the initial weight to points if method
#' \code{"proximity"} is used (Default: \code{1}). For example, if set to
#' values smaller than \code{1} neighbouring points will be weighted less.
#' @param add [`logical`] specifying whether a new offset is to be added.
#' Setting this parameter to \code{FALSE} replaces the current offsets with
#' the new one (Default: \code{TRUE}).
#'
#' @details
#' In the case of \code{"proximity"} weights are assigned to each point, placing
#' higher weight on points further away and with less overlap. Weights are
#' assigned up to a maximum of distance which can be provided by the user
#' (parameter \code{"maxdist"}). This distance is ideally informed by some
#' knowledge of the species to be modelled (e.g., maximum dispersal distance).
#' If not provided, it is set to the distance of the centroid of a minimum
#' convex polygon encircling all observations. The parameter \code{"alpha"} is a
#' weighting factor which can be used to diminish the effect of neighboring
#' points. \cr For a given observation \eqn{i}, the weight \eqn{w} is defined as
#' \deqn{w_i = 1 / (1 + \epsilon)} where \deqn{\epsilon = \sum_{n=1}^{N}((1 -
#' d_n)/d_sac)^\alpha} in which \eqn{N} is the total number of points closer
#' than the maximum distance (\eqn{d_sac}) of point \eqn{i}, and \eqn{d_n} the
#' distance between focal point \eqn{i} and point \eqn{n}.
#'
#' In the case of \code{"thinning"} the intensity \eqn{\lambda} of presence-only
#' records at location \eqn{l} is modelled as \deqn{\log(\lambda_l) = \alpha +
#' \beta X_l + \gamma + \delta Z_l} where \eqn{Z_l} is the bias \code{"layer"},
#' \eqn{\gamma} the (optional) dataset-specific intercept and \eqn{\delta} the
#' bias coefficient. Presence-absence datasets share the covariate coefficients
#' \eqn{\beta} but not \eqn{\delta}. Transformations of the bias layer (e.g. \eqn{\log(Z)})
#' have to be applied before adding it, and priors on \eqn{\delta} can be set via
#' [`add_priors()`] using the name of the layer. If no presence-only dataset is
#' added, the bias variable is ignored.
#'
#' @note
#' **Covariate transformations applied to other predictors need to be applied to bias too.**
#' Another option to consider biases particular in Poisson-point process models
#' is to remove them through an offset. Functionality to do so is available
#' through the [`add_offset_bias()`] method. Setting the method to
#' \code{"offset"} will automatically point to this option.
#'
#' @returns Adds bias control option to a [`distribution`] object.
#'
#' @references
#' * Fithian, W., Elith, J., Hastie, T., & Keith, D. A. (2015). Bias correction in
#' species distribution models: pooling survey and collection data for multiple
#' species. Methods in Ecology and Evolution, 6(4), 424-438. https://doi.org/10.1111/2041-210X.12242
#' * Warton, D.I., Renner, I.W. and Ramp, D., 2013. Model-based control of observer
#' bias for the analysis of presence-only data in ecology. PloS one, 8(11), p.e79168.
#' * Merow, C., Allen, J.M., Aiello-Lammens, M., Silander, J.A., 2016. Improving
#' niche and range estimates with Maxent and point process models by integrating
#' spatially explicit information. Glob. Ecol. Biogeogr. 25, 1022–1036. https://doi.org/10.1111/geb.12453
#' * Botella, C., Joly, A., Bonnet, P., Munoz, F., & Monestiez, P. (2021). Jointly
#' estimating spatial sampling effort and habitat suitability for multiple species
#' from opportunistic presence‐only data. Methods in Ecology and Evolution, 12(5), 933-945.
#'
#' @seealso [add_limits_extrapolation()]
#' @keywords bias offset control
#' @concept spatial bias weighting
#'
#' @examples
#' \dontrun{
#'  x <- distribution(background) |>
#'    add_predictors(covariates) |>
#'    add_control_bias(biasvariable, bias_value = NULL)
#' }
#'
#' @name add_control_bias
NULL

#' @rdname add_control_bias
#' @export
methods::setGeneric(
  "add_control_bias",
  signature = methods::signature("x"),
  function(x, layer, method = "partial", bias_value = NULL, maxdist = NULL, alpha = 1, add = TRUE) standardGeneric("add_control_bias"))

#' @rdname add_control_bias
methods::setMethod(
  "add_control_bias",
  methods::signature(x = "BiodiversityDistribution"),
  function(x, layer, method = "partial", bias_value = NULL, maxdist = NULL, alpha = 1, add = TRUE) {
    assertthat::assert_that(inherits(x, "BiodiversityDistribution"),
                            missing(layer) || is.Raster(layer),
                            is.character(method),
                            is.null(bias_value) || is.numeric(bias_value),
                            is.null(maxdist) || is.numeric(maxdist),
                            (is.numeric(alpha) && alpha > 0),
                            is.logical(add)
    )
    # Match method
    method <- match.arg(method, c("partial", "thinning", "offset", "proximity"), several.ok = FALSE)

    # Make a clone
    y <- x$clone(deep = TRUE)

    if(method %in% c("partial", "thinning", "offset")){
      # Check that background and range align, otherwise raise error
      if(is_comparable_raster(layer, x$background)) {
        layer <- alignRasters(layer, x$background, method = 'bilinear', func = mean, cl = FALSE)
      }

      # Calculate a default bias value if not already set
      if(is.null(bias_value)){
        # Thinning removes the bias term at projection (0), partial uses the observed minimum
        if(method == "thinning") bias_value <- rep(0, terra::nlyr(layer))
        else bias_value <- terra::global(layer, stat = "min", na.rm = TRUE)[,1]
      }

      # Check for infinite values
      assertthat::assert_that(
        terra::nlyr(layer) == length(bias_value),
        all( is.finite( unlist( terra::global(layer, "range", na.rm = TRUE) ) ) ),
        # Thinning allows non-positive (e.g. log-transformed) bias covariates
        method == "thinning" || all( terra::global(layer, "max", na.rm = TRUE)[,1] > 0),
        msg = "Infinite or non-positive values found in the bias layer (maybe log of 0?)."
      )

      # Sanitize names if specified
      if(getOption('ibis.cleannames')) names(layer) <- sanitize_names(names(layer))

      # Now precede depending on method
      if(method %in% c("partial", "thinning")){
        if(getOption('ibis.setupmessages', default = TRUE)) myLog('[Setup]','green','Adding bias controlled variable...')

        if(!is.Waiver(x$get_control())){
          if(getOption('ibis.setupmessages', default = TRUE)) myLog('[Setup]','yellow','Overwriting existing bias variable...')
        }
        # Add to bias control
        y <- y$set_control(type = "bias", layer, method, bias_value)

      } else if(method == "offset") {
        y <- y |> add_offset_bias(layer = layer, add = add)
      }

    } else if (method == "proximity"){
      # Here we use proximity as a weight to any points. Those will be applied
      # during the model training, thus we simply define the bias control here
      if(is.null(maxdist)) maxdist <- 0
      y <- y$set_control(type = "bias", method = method, value = c(maxdist, alpha))
    }
    return(y)
  }
)

#' Remove control from an existing distribution object
#'
#' @description This function allows to remove set control options from an existing [distribution]
#' object.
#'
#' @param x [distribution] (i.e. [`BiodiversityDistribution-class`]) object.
#' @param type A [`character`] vector describing the type of control to be removed.
#' Can be missing.
#'
#' @family control
#' @seealso [add_control_bias()]
#'
#' @return A [`BiodiversityDistribution`] object with matching control settings removed.
#'
#' @examples
#' \dontrun{
#'  x <- distribution(background) |>
#'    add_predictors(covariates) |>
#'    add_control_bias(method = "proximity")
#'  x <- x |> rm_control()
#'  x
#' }
#'
#' @name rm_control
NULL

#' @rdname rm_control
#' @export
methods::setGeneric(
  "rm_control",
  signature = methods::signature("x"),
  function(x, type) standardGeneric("rm_control"))

#' @rdname rm_control
methods::setMethod(
  "rm_control",
  methods::signature(x = "BiodiversityDistribution"),
  function(x, type) {
    assertthat::assert_that(inherits(x, "BiodiversityDistribution"),
                            missing(type) || is.character(type)
    )
    # Make a deep copy
    y <- x$clone(deep = TRUE)

    y <- y$rm_control(type)
    # Return x without control
    return(y)
  }
)
