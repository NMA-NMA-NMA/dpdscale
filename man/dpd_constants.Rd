\name{dpd_constants}
\alias{dpd_constants}
\alias{kappa_g}
\alias{dpd_efficiency}
\title{Constants of the Asymptotic Distribution of the Minimum DPD Estimators}
\description{
Matrices and constants which determine the asymptotic variance-covariance
matrix of the minimum DPD estimators, and asymptotic efficiencies with respect
to the maximum likelihood estimator.
}
\usage{
dpd_constants(family, lambda, ratio = 0)

kappa_g(family, lambda)

dpd_efficiency(family, lambda, ratio = 0)
}
\arguments{
  \item{family}{\code{"weibull"}, \code{"lognormal"} or \code{"loglogistic"}.}
  \item{lambda}{tuning parameter of the DPD, a non-negative number.
    \code{kappa_g} accepts a vector.}
  \item{ratio}{ratio \eqn{c / \beta}{c / beta} between the scale and the
    shape parameter, \code{0} for the logarithmic scale.}
}
\details{
With \eqn{r(z) = (\psi(z), 1 - z \psi(z))^\top}{r(z) = (psi(z), 1 - z psi(z))'},
\eqn{\psi = -g'/g}{psi = -g'/g} and \eqn{\kappa = \lambda c / \beta}{kappa = lambda c / beta},
the matrix \eqn{A_\lambda(\kappa)}{A_lambda(kappa)} is the integral of
\eqn{r(z) r^\top(z) g^{1+\lambda}(z) e^{-\kappa z}}{r(z) r(z)' g^(1+lambda)(z) exp(-kappa z)}
and the vector \eqn{a_\lambda(\kappa)}{a_lambda(kappa)} the integral of
\eqn{r(z) g^{1+\lambda}(z) e^{-\kappa z}}{r(z) g^(1+lambda)(z) exp(-kappa z)}.
They are computed by numerical integration.

For the single sample the asymptotic variance-covariance matrix of the
estimators of the location parameter of the logarithm of the response and of
the shape parameter is
\eqn{D^{-1}(\beta) \Sigma D^{-1}(\beta)}{D^(-1) Sigma D^(-1)}, with
\eqn{D(\beta) = diag(\beta, 1/\beta)}{D = diag(beta, 1/beta)}. On the
logarithmic scale the asymptotic variance-covariance matrix of the estimator
of the slopes is \eqn{\kappa_g(\lambda) \beta^{-2} S^{-1}}{kappa_g(lambda) S^(-1) / beta^2},
where \eqn{S} is the limit of the matrix of sums of squares and products of
the centred explanatory variables divided by the number of observations, and
\code{kappa_g} returns the constant
\eqn{\kappa_g(\lambda) = A_{2\lambda,11} / A_{\lambda,11}^2}{kappa_g(lambda) = A_(2 lambda),11 / A_(lambda),11^2}.

For the Weibull and log-logistic families and \code{ratio > 0} the matrices
are finite only when \code{1 + 2 * lambda > 2 * lambda * ratio}.
}
\value{
\code{dpd_constants} returns a list with the elements
  \item{family, lambda, ratio}{the arguments.}
  \item{A}{the matrix \eqn{A_\lambda(\kappa)}{A_lambda(kappa)}.}
  \item{a}{the vector \eqn{a_\lambda(\kappa)}{a_lambda(kappa)}.}
  \item{A2}{the matrix \eqn{A_{2\lambda}(2\kappa)}{A_(2 lambda)(2 kappa)}.}
  \item{Sigma}{the matrix \eqn{A^{-1} (A_2 - a a^\top) A^{-1}}{A^(-1) (A2 - a a') A^(-1)}.}
  \item{kappa_g}{the constant of the slopes, for \code{ratio = 0}.}
  \item{exists}{logical, whether all the integrals are finite.}
\code{kappa_g} returns a numeric vector.

\code{dpd_efficiency} returns a vector with the ratios between the asymptotic
variances of the minimum DPD estimators and the ones of the maximum likelihood
estimator for the location and the shape parameters of the single sample,
their asymptotic correlation and, for \code{ratio = 0}, the ratio for the
slopes of the regression model.
}
\references{
Martín, N. (2026). The scale of the response in minimum density power
divergence estimation for log-location-scale regression models. Preprint,
Zenodo. \doi{10.5281/zenodo.XXXXXXXX}
}
\examples{
kappa_g("weibull", c(0.2, 0.5))
kappa_g("lognormal", 0.5)
(1 + 0.5^2 / 2)^(3 / 2)        # closed form for the normal density

## Weibull distribution with shape parameter 0.8, lambda = 0.5
dpd_efficiency("weibull", 0.5)                 # logarithmic scale
dpd_efficiency("weibull", 0.5, ratio = 1 / 0.8)  # original scale
}
\keyword{robust}
