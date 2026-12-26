# dpdscale

[![CRAN status](https://www.r-pkg.org/badges/version/dpdscale)](https://CRAN.R-project.org/package=dpdscale)
[![Downloads](https://cranlogs.r-pkg.org/badges/grand-total/dpdscale)](https://CRAN.R-project.org/package=dpdscale)
[![R-CMD-check](https://github.com/NMA-NMA-NMA/dpdscale/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/NMA-NMA-NMA/dpdscale/actions/workflows/R-CMD-check.yaml)

Minimum density power divergence (DPD) estimators for the regression models in
which the logarithm of a positive response follows a location-scale
distribution with a common and unknown shape parameter (Weibull, lognormal and
log-logistic distributions), computed on the logarithmic scale or in any power
scale of the response.

The package accompanies

> Martín, N. (2026). The scale of the response in minimum density power
> divergence estimation for log-location-scale regression models. Preprint,
> Zenodo. https://doi.org/10.5281/zenodo.25112911

## Installation

From CRAN,

```r
install.packages("dpdscale")
```

and the development version from GitHub, with the vignette,

```r
# install.packages("remotes")
remotes::install_github("NMA-NMA-NMA/dpdscale", build_vignettes = TRUE)
```

The package has no compiled code and it only depends on the package `stats`.

## Example

```r
library(dpdscale)

## Weibull model with the inverse power law for the insulating fluid data,
## minimum DPD estimator on the logarithmic scale
fit <- mdpde(time ~ log(voltage), data = fluid, family = "weibull", lambda = 0.5)
summary(fit)

## test of the exponential distribution, shape = 1
wald_shape(fit, beta0 = 1)

## estimated median time to breakdown at 20 kV
predict(fit, newdata = data.frame(voltage = 20), type = "quantile")

## the same estimator in the original scale
mdpde(time ~ log(voltage), data = fluid, family = "weibull", lambda = 0.5, scale = 1)

## is the influence function bounded in the original scale?
if_bounded("weibull", shape = fit$shape, scale = 1)
```

## Contents

| Function | Purpose |
|:--|:--|
| `mdpde()`, `mdpde_fit()` | Minimum DPD estimator in the scale `scale` of the response, with the methods `summary`, `coef`, `vcov`, `residuals`, `weights` and `predict` |
| `wald_test()`, `wald_shape()` | Wald-type tests of linear hypotheses and of the value of the shape parameter |
| `dpd_constants()`, `kappa_g()`, `dpd_efficiency()` | Constants of the asymptotic distribution and asymptotic efficiencies |
| `influence_function()`, `if_bounded()` | Influence function of the single sample and condition for its boundedness |

| Data set | Content |
|:--|:--|
| `fluid` | Times to breakdown of an insulating fluid (Nelson, 1990) |
| `tungsten` | Fracture stress of a tungsten carbide alloy (Green, 1984) |
| `mice` | Lifetimes of mice (Hoel, 1972) |
| `rainfall` | Monthly rainfall of the meteorological subdivisions of India |
| `jkrain` | December rainfall in Jammu and Kashmir |

On the logarithmic scale (`scale = 0`) the estimators are computed by the
scoring algorithm with explicit steps of the article. In the other scales the
objective function is minimized from several starting points. The vignette,
`vignette("dpdscale")`, goes through the examples of the article.

## Scripts of the article

The scripts which produced the numerical results of the article are in the
folder [`paper-scripts`](https://github.com/NMA-NMA-NMA/dpdscale/tree/master/paper-scripts) of this repository, with a table which
relates each script to the results, and the files which they wrote are in
`paper-scripts/results`. They are not part of the installed package.

## Citation

```r
citation("dpdscale")
```

## Licence

GPL (>= 3).
