# Bias thinning (add_control_bias(method = "thinning")) in engines that fit
# presence-only (PO) and presence-absence (PA) data jointly with shared coefficients.
# The bias variable must be estimated from PO data only and be removed at projection.

# PO + PA distribution object with thinning bias control
thinning_test_object <- function(){
  options(ibis.setupmessages = FALSE)
  d <- ibis_test_data(c("bio01_mean_50km", "bio19_mean_50km", "hmi_mean_50km"))
  suppressMessages(
    pa <- add_pseudoabsence(d$virtual_points, template = d$background, field_occurrence = "Observed",
                            settings = pseudoabs_settings(nrpoints = 0, min_ratio = 1, method = "mcp"))
  )
  distribution(d$background) |>
    add_biodiversity_poipo(d$virtual_points, field_occurrence = 'Observed', name = 'PO') |>
    add_biodiversity_poipa(pa, field_occurrence = 'Observed', name = 'PA', docheck = FALSE) |>
    add_predictors(d$predictors[[c("bio01_mean_50km", "bio19_mean_50km")]], transform = 'scale', derivates = 'none') |>
    add_control_bias(layer = d$predictors[["hmi_mean_50km"]], method = "thinning")
}

# Train, then check that the bias coefficient is estimated and a finite prediction exists
expect_thinning_fit <- function(x){
  suppressWarnings(suppressMessages(
    mod <- train(x, "test_thinning", inference_only = FALSE, only_linear = TRUE,
                 varsel = "none", verbose = FALSE)
  ))
  expect_equal(mod$settings$get("bias_variable"), "hmi_mean_50km")
  expect_equal(mod$settings$get("bias_value"), 0)
  # Bias coefficient is part of the (shared) model summary
  s <- summary(mod)
  expect_true(any(grepl("hmi_mean_50km", c(rownames(s), unlist(lapply(s, as.character))))))
  pred <- mod$get_data("prediction")
  expect_s4_class(pred, "SpatRaster")
  expect_true(is.finite(terra::global(pred[[1]], "mean", na.rm = TRUE)[, 1]))
  invisible(mod)
}

test_that('Bias thinning with engine_inla', {
  skip_on_cran()
  skip_if_not_installed("INLA")
  expect_thinning_fit(thinning_test_object() |> engine_inla())
})

test_that('Bias thinning with engine_inlabru', {
  skip_on_cran()
  skip_if_not_installed("INLA")
  skip_if_not_installed("inlabru")
  mod <- expect_thinning_fit(thinning_test_object() |> engine_inlabru())
  # First dataset is the intercept reference, so all intercepts are identified
  s <- summary(mod)
  expect_false("Intercept_po_poipo" %in% s$variable)
  expect_true(all(s$sd[grepl("Intercept", s$variable)] < 5))
})

test_that('Bias thinning with engine_stan', {
  skip_on_cran()
  skip_if_not_installed("cmdstanr")
  skip_if(tryCatch(is.null(cmdstanr::cmdstan_path()), error = function(e) TRUE), "No cmdstan path")
  mod <- expect_thinning_fit(thinning_test_object() |> engine_stan(algorithm = "optimize"))
  # The shared design matrix has zero bias values for all PA rows
  dl <- mod$model$stan$data
  X <- dl$X[, mod$model$stan$feature_names == "hmi_mean_50km"]
  pa_id <- which(sapply(mod$model$biodiversity, function(z) z$type) == "poipa")
  expect_true(all(X[dl$dataset == pa_id] == 0))
  expect_true(any(X[dl$dataset != pa_id] != 0))
})

test_that('Bias thinning with engine_scampr', {
  skip_on_cran()
  skip_if_not_installed("scampr")
  skip_if_not_installed("TMB")
  expect_thinning_fit(thinning_test_object() |> engine_scampr())
})
