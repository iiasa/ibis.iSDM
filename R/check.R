#' Check objects in the package for common errors or issues
#'
#' @description Not always is there enough data or sufficient information to
#' robustly infer the suitable habitat or niche of a species. As many SDM
#' algorithms are essentially regression models, similar assumptions about model
#' convergence, homogeneity of residuals and inference usually apply (although
#' often ignored). This function simply checks the respective input object for
#' common issues or mistakes.
#'
#' @param obj A [`BiodiversityDistribution`], [`DistributionModel`],
#'   [`BiodiversityScenario`] or [`Engine`] object.
#' @param stoponwarning [`logical`] Should check return a stop if warning is raised?
#' (Default: \code{FALSE}).
#'
#' @details Different checks are implemented depending on the supplied object
#'
#' * [`BiodiversityDistribution`]
#' - Reports observation and predictor counts, and flags small samples or a
#'   predictor count that meets or exceeds the observation count
#' - Checks observation CRS and overlap with the background when spatial data
#'   and coordinate systems are available
#'
#' * [`DistributionModel`]
#' - Reports observation and predictor counts and checks model convergence
#' - Check if model is found
#' - Checks coefficient availability and reports coefficient uncertainty when
#'   the engine supplies it
#' - Check if there are unusual outliers in prediction (using 10 median absolute deviation)
#' - Check if threshold is larger than layer
#' - Skips prediction checks when no prediction output is available
#' - Report mesh geometry for INLA and INLABRU models
#'
#' * [`Engine`]
#' - Report mesh geometry when an INLA or INLABRU mesh is available
#'
#' * [`BiodiversityScenario`]
#' - Check if scenario layers are valid
#'
#' @note This function will likely be expanded with additional checks in the
#' future. If you have ideas, please let them know per issue.
#'
#' @returns Message outputs
#'
#' @keywords misc
#'
#' @examples
#' \dontrun{
#'  # Where mod is an estimated DistributionModel
#'  check(mod)
#' }
#'
#' @name check
NULL

.check_inla_mesh <- function(status, mesh, background = NULL) {
  if (is.null(mesh) || is.Waiver(mesh)) {
    status$Messages <- c(
      status$Messages,
      "INLA mesh is not available yet; check the fitted model to assess its mesh."
    )
    return(status)
  }

  report <- tryCatch(.mesh_quality(mesh, background), error = function(e) e)
  if (inherits(report, "error")) {
    status$Warnings <- c(
      status$Warnings,
      paste0("INLA mesh quality check failed: ", conditionMessage(report))
    )
    return(status)
  }

  metric_lines <- vapply(seq_len(nrow(report$metrics)), function(i) {
    metric <- report$metrics[i, ]
    values <- unlist(metric[c("minimum", "q25", "median", "q75", "maximum")],
                     use.names = FALSE)
    values <- format(signif(values, 4), trim = TRUE, scientific = FALSE)
    paste0("  ", metric$metric, " (", metric$units, "): ",
           paste(values, collapse = " / "))
  }, character(1))

  status$Messages <- c(
    status$Messages,
    paste0("INLA mesh quality report: ", report$n_vertices, " vertices, ",
           report$n_triangles, " triangles."),
    metric_lines
  )
  if (!is.null(report$background_coverage)) {
    status$Messages <- c(
      status$Messages,
      paste0("  Background coverage: ",
             formatC(100 * report$background_coverage, format = "f", digits = 1), "%.")
    )
  }

  status
}

.check_data_counts <- function(status, observations, predictors, label) {
  if (length(observations) != 1L || !is.finite(observations)) return(status)

  predictor_text <- if (is.null(predictors)) {
    "an unknown number of predictors"
  } else {
    paste(predictors, "predictors")
  }
  status$Messages <- c(
    status$Messages,
    paste0(label, ": ", observations, " observations and ", predictor_text, ".")
  )

  if (observations < 100) {
    status$Warnings <- c(status$Warnings,
                         paste0("Fewer than 100 observations found (", observations, ")."))
  }
  if (!is.null(predictors) && is.finite(predictors) && predictors >= observations) {
    status$Warnings <- c(
      status$Warnings,
      paste0("Predictor count (", predictors,
             ") meets or exceeds observation count (", observations, ").")
    )
  }

  status
}

.check_spatial_observations <- function(status, observations, background, label) {
  if (!inherits(observations, "sf") || !inherits(background, "sf")) return(status)

  observation_crs <- sf::st_crs(observations)
  background_crs <- sf::st_crs(background)
  if (is.na(observation_crs) || is.na(background_crs)) return(status)

  if (observation_crs != background_crs) {
    status$Warnings <- c(
      status$Warnings,
      paste0("Observation dataset '", label,
             "' uses a different CRS from the background.")
    )
    observations <- tryCatch(
      sf::st_transform(observations, crs = background_crs),
      error = function(e) e
    )
    if (inherits(observations, "error")) return(status)
  }

  intersects <- tryCatch(
    lengths(sf::st_intersects(observations, background)) > 0L,
    error = function(e) NULL
  )
  if (is.null(intersects)) return(status)

  outside <- sum(!intersects)
  if (outside > 0L) {
    status$Warnings <- c(
      status$Warnings,
      paste0(outside, " of ", length(intersects), " observations in dataset '",
             label, "' fall outside the background.")
    )
  }
  status
}

.check_coefficient_uncertainty <- function(status, coefficients) {
  if (!is.data.frame(coefficients) || nrow(coefficients) == 0L) return(status)

  normalized_names <- tolower(gsub("[^[:alnum:]]", "", names(coefficients)))
  dispersion <- which(normalized_names %in% c("sigma", "sd", "stddev", "se", "stderr",
                                               "stderror", "standarderror", "standarddeviation"))
  lower <- which(normalized_names %in% c("lower", "lowerci", "confintlower", "25"))[1]
  upper <- which(normalized_names %in% c("upper", "upperci", "confintupper", "975"))[1]

  uncertainty_rows <- rep(FALSE, nrow(coefficients))
  invalid <- FALSE
  for (column in dispersion) {
    values <- suppressWarnings(as.numeric(coefficients[[column]]))
    finite <- is.finite(values)
    if (any(finite)) {
      uncertainty_rows <- uncertainty_rows | finite
      invalid <- invalid || any(!finite) || any(values[finite] < 0)
    }
  }

  if (!is.na(lower) && !is.na(upper)) {
    lo <- suppressWarnings(as.numeric(coefficients[[lower]]))
    hi <- suppressWarnings(as.numeric(coefficients[[upper]]))
    finite <- is.finite(lo) & is.finite(hi)
    if (any(finite)) {
      uncertainty_rows <- uncertainty_rows | finite
      invalid <- invalid || any(is.finite(lo) != is.finite(hi)) || any(lo[finite] > hi[finite])
    }
  }

  available <- sum(uncertainty_rows)
  if (available == 0L) {
    status$Messages <- c(status$Messages,
                         "Coefficient uncertainty is not available from this model.")
  } else {
    status$Messages <- c(
      status$Messages,
      paste0("Coefficient uncertainty available for ", available, " of ",
             nrow(coefficients), " coefficients.")
    )
    if (invalid) {
      status$Warnings <- c(
        status$Warnings,
        "Some coefficient uncertainty estimates are missing or invalid."
      )
    }
  }

  status
}

#' @rdname check
#' @export
methods::setGeneric(
  "check",
  signature = methods::signature("obj", "stoponwarning"),
  function(obj, stoponwarning = FALSE) standardGeneric("check"))

#' @rdname check
methods::setMethod(
  "check",
  methods::signature(obj = "ANY"),
  function(obj, stoponwarning = FALSE) {
    assertthat::assert_that(
      is.logical(stoponwarning)
    )

    # Messages
    ms <- list(Warnings = character(), Messages = character())

    # Type specific checks
    if(inherits(obj,"BiodiversityDistribution")){

      # Check if necessary data is there
      if(is.Waiver(obj$get_biodiversity_types())){
        ms$Warnings <- append(ms$Warnings, "No biodiversity data added.")
      } else {
        counts <- as.numeric(obj$biodiversity$get_observations())
        observations <- sum(counts, na.rm = TRUE)
        predictor_names <- obj$get_predictor_names()
        predictors <- if (is.Waiver(predictor_names)) NULL else length(predictor_names)
        ms <- .check_data_counts(ms, observations, predictors, "Input data")

        if (inherits(obj$background, "sf") && is.list(obj$biodiversity$data)) {
          for (id in names(obj$biodiversity$data)) {
            dataset <- obj$biodiversity$data[[id]]
            data <- tryCatch(dataset$get_data(), error = function(e) NULL)
            label <- if (!is.null(dataset$name)) dataset$name else id
            ms <- .check_spatial_observations(ms, data, obj$background, label)
          }
        }
      }

      # Check predictors
      if(is.Waiver(obj$get_predictor_names())){
        ms$Warnings <- append(ms$Warnings, "No predictors added.")
      }

      if (!is.Waiver(obj$engine) && inherits(obj$engine, "Engine") &&
          obj$engine$get_class() %in% c("INLA-Engine", "INLABRU-Engine")) {
        background <- if (inherits(obj$background, "sf")) obj$background else NULL
        ms <- .check_inla_mesh(ms, obj$engine$get_data("mesh"), background)
      }

    }
    if(inherits(obj, "DistributionModel")){

      fit <- obj$get_data("fit_best")
      # Did the model exist?
      if(is.Waiver(fit)){
        ms$Warnings <- append(ms$Warnings, "No fitted model found!")
      } else {
        biodiversity <- obj$model$biodiversity
        if (is.list(biodiversity) && length(biodiversity) > 0L) {
          counts <- vapply(biodiversity, function(dataset) {
            if (is.null(dataset$observations)) 0L else nrow(dataset$observations)
          }, integer(1))
          predictor_names <- obj$model$predictors_names
          predictors <- if (is.null(predictor_names) || is.Waiver(predictor_names)) {
            NULL
          } else {
            length(predictor_names)
          }
          ms <- .check_data_counts(ms, sum(counts), predictors, "Training data")

          if (inherits(obj$model$background, "sf")) {
            for (i in seq_along(biodiversity)) {
              dataset <- biodiversity[[i]]
              label <- if (!is.null(dataset$name)) dataset$name else names(biodiversity)[i]
              ms <- .check_spatial_observations(
                ms, dataset$observations, obj$model$background, label
              )
            }
          }
        }

        converged <- tryCatch(obj$has_converged(), error = function(e) NA)
        converged <- tryCatch(as.logical(converged), error = function(e) NA)
        if (length(converged) != 1L) converged <- NA
        if (isTRUE(converged)) {
          ms$Messages <- c(ms$Messages, "Model reports convergence.")
        } else if (isFALSE(converged)) {
          ms$Warnings <- append(ms$Warnings, "Model likely has not converged!")
        } else {
          ms$Messages <- c(ms$Messages, "Model convergence status is unavailable.")
        }

        coefficients <- tryCatch(obj$get_coefficients(), error = function(e) NULL)
        if (!is.data.frame(coefficients) || nrow(coefficients) == 0L) {
          ms$Warnings <- append(ms$Warnings, "No coefficients in the model!")
        } else {
          if (ncol(coefficients) >= 2L && is.numeric(coefficients[[2L]])) {
            estimates <- coefficients[[2L]]
            estimates <- estimates[is.finite(estimates)]
            co <- if (length(estimates) > 0L) {
              tryCatch(rm_outlier_revjack(estimates, procedure = "missing"),
                       error = function(e) e)
            } else {
              numeric()
            }
            if (inherits(co, "error")) {
              ms$Messages <- c(ms$Messages,
                               paste0("Coefficient outlier check skipped: ",
                                      conditionMessage(co)))
            } else if (anyNA(co)) {
              ms$Warnings <- append(ms$Warnings,
                                    "Likely unstable coefficient in model (outlier)!")
            }
          }
          ms <- .check_coefficient_uncertainty(ms, coefficients)
        }
      }

      prediction <- tryCatch(obj$get_data("prediction"), error = function(e) new_waiver())
      if (is.Waiver(prediction) || !is.Raster(prediction)) {
        ms$Messages <- c(ms$Messages,
                         "No fitted prediction output; prediction checks skipped.")
      } else {
        prediction_layer <- if ("mean" %in% names(prediction)) prediction[["mean"]] else prediction[[1L]]
        threshold <- tryCatch(obj$get_thresholdvalue(), error = function(e) new_waiver())

        if (!is.Waiver(threshold) && is.numeric(threshold) &&
            length(threshold) == 1L && is.finite(threshold)) {
          maximum <- tryCatch(terra::global(prediction_layer, "max", na.rm = TRUE)[, 1],
                              error = function(e) NA_real_)
          if (length(maximum) == 1L && is.finite(maximum) && threshold >= maximum) {
            ms$Warnings <- append(ms$Warnings, "Threshold larger than prediction!")
          }
        }

        values <- terra::values(prediction_layer, mat = FALSE)
        values <- values[is.finite(values)]
        if (length(values) > 0L) {
          prediction_median <- median(values)
          prediction_mad <- 1.4826 * median(abs(values - prediction_median))
          if (any(values > prediction_median + (10 * prediction_mad))) {
            ms$Warnings <- append(ms$Warnings,
                                  "Single outlier in prediction. Likely overfit!")
          }
        }
      }

      if (obj$name %in% c("INLA-Model", "INLABRU-Model")) {
        background <- if (inherits(obj$model$background, "sf")) obj$model$background else NULL
        ms <- .check_inla_mesh(ms, obj$fits[["mesh"]], background)
      }
    }

    if (inherits(obj, "Engine") &&
        obj$get_class() %in% c("INLA-Engine", "INLABRU-Engine")) {
      ms <- .check_inla_mesh(ms, obj$get_data("mesh"))
    }

    if(inherits(obj, "BiodiversityScenario")){
      invisible()
    }

    for(entry in ms$Messages){
      myLog("[Checks]", col = "green", entry)
    }

    # Check for warnings
    if(stoponwarning){
      # Check if there are any warnings
      if(any(length(ms$Warnings)>0)){
        cli::cli_abort("Warning raised during checks!")
      }
    }
    # Compile
    for(entry in ms$Warnings){
      myLog("[Checks]",col = "yellow", entry)
    }
  }
)
