\name{wald_test}
\alias{wald_test}
\alias{wald_shape}
\title{Wald-Type Tests Based on the Minimum DPD Estimators}
\description{
Wald-type tests of linear hypotheses about the regression coefficients and
of the value of the shape parameter.
}
\usage{
wald_test(object, L = NULL, rhs = 0)

wald_shape(object, beta0 = 1)
}
\arguments{
  \item{object}{an object of class \code{"mdpde"}.}
  \item{L}{matrix of the linear hypothesis, with one row for each restriction.
    Its columns correspond to the regression coefficients, intercept
    included, and optionally a last column to the shape parameter. With
    \code{NULL}, the hypothesis is that all the slopes are zero.}
  \item{rhs}{right-hand side of the hypothesis, a number or a vector with one
    element for each restriction.}
  \item{beta0}{value of the shape parameter under the null hypothesis.}
}
\details{
\code{wald_test} tests the null hypothesis \code{L \%*\% coef(object) = rhs}
with the statistic which is the quadratic form of the difference in the
inverse of its estimated variance-covariance matrix. Its asymptotic
distribution under the null hypothesis is chi-square with as many degrees of
freedom as rows of \code{L}. On the logarithmic scale and for hypotheses
about the slopes it coincides with the explicit statistic of the reference.

\code{wald_shape} tests that the shape parameter is \code{beta0}. For the
Weibull family and \code{beta0 = 1} it is a test of the exponential
distribution within the Weibull regression model.
}
\value{
An object of class \code{"htest"}.
}
\references{
Martín, N. (2026). The scale of the response in minimum density power
divergence estimation for log-location-scale regression models. Preprint,
Zenodo. \doi{10.5281/zenodo.NNNNNNNN}
}
\seealso{
\code{\link{mdpde}}.
}
\examples{
fit <- mdpde(stress ~ log(rate), data = tungsten, family = "weibull", lambda = 0.5)
## absence of effect of the stress rate
wald_test(fit)
## the same hypothesis written with its matrix
wald_test(fit, L = matrix(c(0, 1), nrow = 1))

## exponential distribution for the insulating fluid data
fit <- mdpde(time ~ log(voltage), data = fluid, family = "weibull", lambda = 0.5)
wald_shape(fit, beta0 = 1)
}
\keyword{htest}
