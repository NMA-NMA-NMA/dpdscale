\name{influence_function}
\alias{influence_function}
\alias{if_bounded}
\title{Influence Function of the Minimum DPD Estimators for a Single Sample}
\description{
Influence function of the minimum DPD estimators of the location parameter of
the logarithm of the response and of the shape parameter, for a single sample
and a given scale of the response, and condition for its boundedness.
}
\usage{
influence_function(x, family, shape, lambda, scale = 0, location = 0)

if_bounded(family, shape, scale = 0)
}
\arguments{
  \item{x}{positive values at which the influence function is evaluated.}
  \item{family}{\code{"weibull"}, \code{"lognormal"} or \code{"loglogistic"}.}
  \item{shape}{shape parameter, a positive number. \code{if_bounded} accepts
    a vector.}
  \item{lambda}{tuning parameter of the DPD, a positive number.}
  \item{scale}{scale \eqn{c} in which the estimator is computed.}
  \item{location}{location parameter of the logarithm of the response, that
    is, the logarithm of the scale parameter of the response.}
}
\details{
On the logarithmic scale the influence function is bounded for the three
families and every value of the shape parameter. For the Weibull and
log-logistic families and a positive scale \eqn{c} it is bounded if and only
if the shape parameter is larger than \eqn{c}, so that in the original scale
it is not bounded when the shape parameter is not larger than one. For the
lognormal family it is bounded in every scale. The case of a negative scale
with the Weibull and log-logistic families is not studied in the reference,
and \code{if_bounded} returns \code{NA}.
}
\value{
\code{influence_function} returns a matrix with one row for each element of
\code{x} and the columns \code{location} and \code{shape}.

\code{if_bounded} returns a logical vector.
}
\references{
Martín, N. (2026). The scale of the response in minimum density power
divergence estimation for log-location-scale regression models. Preprint,
Zenodo. \doi{10.5281/zenodo.24585239}
}
\examples{
x <- 10^c(-8, -4, -2, 0, 2)
## Weibull distribution with shape parameter 0.8
influence_function(x, "weibull", shape = 0.8, lambda = 0.5, scale = 0)
influence_function(x, "weibull", shape = 0.8, lambda = 0.5, scale = 1)
if_bounded("weibull", shape = c(0.8, 1, 1.5), scale = 1)
}
\keyword{robust}
