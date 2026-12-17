# Create new package environment
.pkgenv <- new.env(parent = emptyenv())

# For unloading a package
.onUnload <- function(libpath) {}

# What to do on loading the package
.onLoad <- function(libname, pkgname) {
  op.ibis <- list(
    # Set some default ibis options
    ibis.setupmessages = TRUE,
    # Option to have variable names "cleaned" by default
    ibis.cleannames = TRUE,
    # Known seed (not drawn from the RNG to leave the user's random stream untouched)
    ibis.seed = 1000 + Sys.getpid(),
    # Known engines
    ibis.engines = c('GDB-Model','BART-Model',
                     'INLABRU-Model','BREG-Model','GLMNET-Model',
                     'GLM-Model', 'SCAMPR-Model',
                     'INLA-Model','STAN-Model','XGBOOST-Model'),
    # Names of priors
    ibis.priors = c('INLAPrior', 'BARTPrior', 'GDBPrior','GLMNETPrior',
                    'XGBPrior', 'XGBInteractionPrior',
                    'BREGPrior', 'STANPrior'),
    # Use the future package for any options. Default is FALSE
    ibis.nthread = max(1, parallel::detectCores() - 1, na.rm = TRUE),
    ibis.runparallel = FALSE,
    ibis.futurestrategy = "sequential",
    # Other dependencies not directly added in DESCRIPTION (to minimize potential
    # issues)
    ibis.dependencies = c(
      "scales", "biscale", "modEvA", "dplyr", "geodist", "geosphere", "progress",
      "glmnet", "glmnetUtils", "xgboost","BoomSpikeSlab", "INLA", "inlabru",
      "gnlm", "cubelyr", "matrixStats", "Boruta", "abess",
      "gdalUtilities", # New gdalUtilities package
      "dbarts", "mboost", "rstan", "cmdstanr", "biscale",
      # Mechanistic stuff
      "poems", "BiocManager"
    ),
    # Set default corrrelation coefficient threshold for evaluating correlated
    # predictors
    ibis.corPred = 0.7,
    # Set default settings for pseudo-absence sampling
    ibis.pseudoabsence = pseudoabs_settings()
  )
  # Only set options the user has not set already
  toset <- !(names(op.ibis) %in% names(options()))
  if(any(toset)) options(op.ibis[toset])
  invisible()
}
