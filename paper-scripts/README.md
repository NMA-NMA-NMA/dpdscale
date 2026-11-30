# Scripts of the article

These are the R scripts which produced the numerical results of

> Martín, N. (2026). The scale of the response in minimum density power
> divergence estimation for log-location-scale regression models.
> https://doi.org/10.5281/zenodo.24585240

They are the original scripts, unchanged except for the paths of the data
files, and they do not use the functions of the package. They are kept in the
repository but are not part of the installed package. Each one is self-contained and requires no package, except
where it is said. The functions of the package were written from them.

| Script | Results of the article |
|:--|:--|
| `weibull_escalas.R`, `loglogistic_escalas.R`, `lognormal_escalas.R` | Ratios of asymptotic variances and correlations, values of the influence function, simulation with contaminated single samples, numerical check of the equivariance |
| `weibull_boudt_croux.R` | Comparison with the explicit robust estimators of the Weibull parameters, asymptotic efficiencies, simulation and data of the lifetimes of mice |
| `wald_regression_contamination.R` | Sizes of the Wald-type tests with a continuous explanatory variable (Part A), size and power of the test of the slope with contaminated observations (Part B) |
| `lognormal_wald_dos_muestras_v2.R` | Wald-type tests for the equality of two lognormal means, with separate and with common shape parameters |
| `nelson_fluid_regression.R` | Insulating fluid data, estimates, tests and sensitivity |
| `checks_pending.R` | Insulating fluid data, diagnostics of the three fits (Part 1), numerical checks of the equivariance and of the invariance of the Wald-type statistic (Part 2) |
| `green_regression.R` | Fracture stress data |
| `rainfall_scales.R` | Monthly rainfall, fits of the single samples in the two scales |
| `rainfall_trend_selection_v2.R` | Monthly rainfall, trend model and choice of the tuning parameter and of the scale |
| `influence_check_weibull.R` | Product of the score function of the shape parameter and the power of the density function near zero |
| `onestep_logscale.R`, `scoring_checks.R` | Scoring algorithm on the logarithmic scale, checks against the minimization of the objective function |
| `checks_books.R` | Checks of the data and of the published maximum likelihood fits |
| `compare_rainfall_files.R` | Comparison of the rainfall file used with the official one |

## Notes

- The simulations take from several minutes to hours. The number of
  replications is set at the beginning of each script or of each part.
- `rainfall_scales.R`, `rainfall_trend_selection_v2.R`,
  `compare_rainfall_files.R` and Part C of `scoring_checks.R` read the file
  `rainfall.csv`, the resource "Sub Divisional Monthly Rainfall from 1901 to
  2017" of the Open Government Data Platform India, https://www.data.gov.in.
  The path of the file is written at the beginning of each script. The same
  data are the data set `rainfall` of the package, with the names of the
  columns of the file, so that the line which reads the file can be replaced
  by `d <- dpdscale::rainfall`.
- The folder `results` contains the files written by the rainfall scripts in
  the runs of the article: `rainfall_results.csv` (`rainfall_scales.R`),
  `rainfall_trend_results.csv` and `rainfall_selection_results.csv`
  (`rainfall_trend_selection_v2.R`) and `rainfall_scoring_check.csv` (Part C
  of `scoring_checks.R`).
- `checks_books.R` uses the package `survival` and
  `nelson_fluid_regression.R` the package `Sleuth3`, only to check the data
  and only if they are installed.
- In the scripts the tuning parameter is called `tau` or `lambda`, and the
  scale `c` or `cc`.
