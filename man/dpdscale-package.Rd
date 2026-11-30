\name{dpdscale-package}
\alias{dpdscale-package}
\alias{dpdscale}
\docType{package}
\title{Minimum Density Power Divergence Estimation for Log-Location-Scale Regression Models and the Scale of the Response}
\description{
Minimum density power divergence (DPD) estimators for the regression models in
which the logarithm of a positive response follows a location-scale
distribution with a common and unknown shape parameter, computed on the
logarithmic scale or in any power scale of the response.
}
\details{
The model is \eqn{\log X_i = x_i^\top \gamma + \varepsilon_i / \beta}{log X_i = x_i' gamma + eps_i / beta},
where \eqn{\varepsilon_i}{eps_i} has a known density \eqn{g}, \eqn{\gamma}{gamma}
contains the intercept and the slopes and \eqn{\beta}{beta} is the shape
parameter of \eqn{X_i}. The families are the Weibull (type I extreme value
density), lognormal (normal density) and log-logistic (logistic density)
distributions. The model without explanatory variables is the single sample.

The minimum DPD estimators are not invariant under transformations of the
response. The estimator in the scale \eqn{c} is the one computed with the
density function of \eqn{X_i^c}{X_i^c}, with \eqn{c = 1} for the original
scale, and \eqn{c = 0} denotes the logarithmic scale, \eqn{\log X_i}{log X_i}.

The main functions are \code{\link{mdpde}}, which fits the model,
\code{\link{wald_test}} and \code{\link{wald_shape}} for Wald-type tests,
\code{\link{dpd_constants}}, \code{\link{kappa_g}} and
\code{\link{dpd_efficiency}} for the constants of the asymptotic distribution,
and \code{\link{influence_function}} and \code{\link{if_bounded}} for the
influence function of the single sample.

The scripts which produced the numerical results of the reference are in the
folder \code{paper-scripts} of the source repository of the package, whose
address is given in the field \code{URL} of the file \code{DESCRIPTION}. They
are not installed with the package.
}
\author{
Nirian Martín, Complutense University of Madrid.
}
\references{
Martín, N. (2026). The scale of the response in minimum density power
divergence estimation for log-location-scale regression models. Preprint,
Zenodo. \doi{10.5281/zenodo.24585239}
}
\keyword{package}
