# Check objects in the package for common errors or issues

Not always is there enough data or sufficient information to robustly
infer the suitable habitat or niche of a species. As many SDM algorithms
are essentially regression models, similar assumptions about model
convergence, homogeneity of residuals and inference usually apply
(although often ignored). This function simply checks the respective
input object for common issues or mistakes.

## Usage

``` r
check(obj, stoponwarning = FALSE)

# S4 method for class 'ANY'
check(obj, stoponwarning = FALSE)
```

## Arguments

- obj:

  A
  [`BiodiversityDistribution`](https://iiasa.github.io/ibis.iSDM/reference/BiodiversityDistribution-class.md),
  [`DistributionModel`](https://iiasa.github.io/ibis.iSDM/reference/DistributionModel-class.md),
  [`BiodiversityScenario`](https://iiasa.github.io/ibis.iSDM/reference/BiodiversityScenario-class.md)
  or
  [`Engine`](https://iiasa.github.io/ibis.iSDM/reference/Engine-class.md)
  object.

- stoponwarning:

  [`logical`](https://rdrr.io/r/base/logical.html) Should check return a
  stop if warning is raised? (Default: `FALSE`).

## Value

Message outputs

## Details

Different checks are implemented depending on the supplied object

- [`BiodiversityDistribution`](https://iiasa.github.io/ibis.iSDM/reference/BiodiversityDistribution-class.md)

&nbsp;

- Reports observation and predictor counts, and flags small samples or a
  predictor count that meets or exceeds the observation count

- Checks observation CRS and overlap with the background when spatial
  data and coordinate systems are available

&nbsp;

- [`DistributionModel`](https://iiasa.github.io/ibis.iSDM/reference/DistributionModel-class.md)

&nbsp;

- Reports observation and predictor counts and checks model convergence

- Check if model is found

- Checks coefficient availability and reports coefficient uncertainty
  when the engine supplies it

- Check if there are unusual outliers in prediction (using 10 median
  absolute deviation)

- Check if threshold is larger than layer

- Skips prediction checks when no prediction output is available

- Report mesh geometry for INLA and INLABRU models

&nbsp;

- [`Engine`](https://iiasa.github.io/ibis.iSDM/reference/Engine-class.md)

&nbsp;

- Report mesh geometry when an INLA or INLABRU mesh is available

&nbsp;

- [`BiodiversityScenario`](https://iiasa.github.io/ibis.iSDM/reference/BiodiversityScenario-class.md)

&nbsp;

- Check if scenario layers are valid

## Note

This function will likely be expanded with additional checks in the
future. If you have ideas, please let them know per issue.

## Examples

``` r
if (FALSE) { # \dontrun{
 # Where mod is an estimated DistributionModel
 check(mod)
} # }
```
