\name{mdpde}
\alias{mdpde}
\alias{mdpde_fit}
\alias{print.mdpde}
\alias{summary.mdpde}
\alias{print.summary.mdpde}
\alias{coef.mdpde}
\alias{vcov.mdpde}
\alias{residuals.mdpde}
\alias{weights.mdpde}
\alias{predict.mdpde}
\alias{nobs.mdpde}
\title{Minimum DPD Estimator of a Log-Location-Scale Regression Model}
\description{
Fits the regression model in which the logarithm of a positive response
follows a location-scale distribution with a common and unknown shape
parameter, with the minimum density power divergence estimator computed in a
given scale of the response.
}
\usage{
mdpde(formula, data, family = c("weibull", "lognormal", "loglogistic"),
      lambda = 0.5, scale = 0, method = c("auto", "scoring", "optim"),
      control = list())

mdpde_fit(X, y, family = "weibull", lambda = 0.5, scale = 0,
          method = c("auto", "scoring", "optim"), control = list())

\method{print}{mdpde}(x, digits = max(3L, getOption("digits") - 3L), ...)
\method{summary}{mdpde}(object, ...)
\method{print}{summary.mdpde}(x, digits = max(3L, getOption("digits") - 3L), ...)
\method{coef}{mdpde}(object, ...)
\method{vcov}{mdpde}(object, ...)
\method{residuals}{mdpde}(object, ...)
\method{weights}{mdpde}(object, ...)
\method{predict}{mdpde}(object, newdata = NULL, type = c("link", "quantile"),
        p = 0.5, ...)
\method{nobs}{mdpde}(object, ...)
}
\arguments{
  \item{formula}{a formula whose left-hand side is the positive response, in
    its original units and not in logarithms, and whose right-hand side
    contains the explanatory variables. The model must contain the intercept.
    For a single sample, \code{x ~ 1}.}
  \item{data}{an optional data frame with the variables of the formula.}
  \item{family}{distribution of the response, \code{"weibull"},
    \code{"lognormal"} or \code{"loglogistic"}.}
  \item{lambda}{tuning parameter of the DPD, a non-negative number. The value
    \code{0} gives the maximum likelihood estimator.}
  \item{scale}{scale \eqn{c} in which the estimator is computed, \code{0} for
    the logarithmic scale and \code{1} for the original scale.}
  \item{method}{\code{"scoring"} is the scoring algorithm with explicit steps,
    which is only available for \code{scale = 0}. \code{"optim"} minimizes
    the objective function. \code{"auto"} uses the scoring algorithm when
    \code{scale = 0} and \code{lambda > 0}, and the minimization otherwise or
    if the scoring algorithm does not converge.}
  \item{control}{a list with the elements \code{tol} (tolerance of the scoring
    algorithm, \code{1e-10}), \code{maxit} (maximum number of iterations of
    the scoring algorithm, \code{1000}) and \code{refine} (if \code{TRUE},
    the default, each minimization is a quasi-Newton method followed by the
    Nelder-Mead method and by a second quasi-Newton step with a small
    tolerance).}
  \item{X}{model matrix, whose first column must be the intercept.}
  \item{y}{logarithm of the response.}
  \item{x, object}{an object of class \code{"mdpde"}, or of class
    \code{"summary.mdpde"} for its print method.}
  \item{digits}{number of significant digits.}
  \item{newdata}{an optional data frame with the values of the explanatory
    variables for the predictions.}
  \item{type}{\code{"link"} gives the location parameter of the logarithm of
    the response, and \code{"quantile"} the quantile of order \code{p} of the
    response.}
  \item{p}{order of the quantile, \code{0.5} for the median.}
  \item{...}{further arguments, not used.}
}
\details{
The model is \eqn{\log X_i = x_i^\top \gamma + \varepsilon_i / \beta}{log X_i = x_i' gamma + eps_i / beta},
with \eqn{\varepsilon_i}{eps_i} of density \eqn{g}, the type I extreme value
density for the Weibull family, the normal density for the lognormal family
and the logistic density for the log-logistic family. For the lognormal
family the shape parameter is the reciprocal of the standard deviation of the
logarithm of the response.

On the logarithmic scale the scoring algorithm is started from a robust
estimator. With one explanatory variable it is the Theil-Sen estimator of the
slope, and for the intercept and the shape parameter the estimators obtained
by equating the median and the median absolute deviation of the residuals to
the ones of the density \eqn{g}. The convergence of the algorithm has not
been proved, and \code{converged} should be checked.

In the other scales the objective function is not convex and it can be very
flat in the regression coefficients. The minimization is started from the
maximum likelihood estimator, from the robust estimator and from least
squares, and the solution with the smallest objective function is kept.

The variance-covariance matrix is the estimate of
\eqn{J^{-1} K J^{-1}}{J^(-1) K J^(-1)} computed with the matrices of each
observation at the estimates. For the Weibull and log-logistic families and
\code{scale > 0} it only exists when
\code{shape * (1 + 2 * lambda) > 2 * scale * lambda}, and otherwise it is
returned with missing values and a warning.

\code{weights} gives the weight of each observation in the estimating
equations, relative to the largest one, and \code{residuals} the standardized
residuals \eqn{\beta (\log x_i - x_i^\top \gamma)}{beta (log x_i - x_i' gamma)}
at the estimates.
}
\value{
\code{mdpde} and \code{mdpde_fit} return an object of class \code{"mdpde"}, a
list with the elements
  \item{coefficients}{estimates of the intercept and of the slopes.}
  \item{shape}{estimate of the shape parameter.}
  \item{vcov}{estimated variance-covariance matrix of the regression
    coefficients and of the shape parameter.}
  \item{family, lambda, scale, n}{the family, the tuning parameter, the scale
    and the number of observations.}
  \item{linear.predictors}{estimated location parameters of the logarithm of
    the response.}
  \item{residuals}{standardized residuals.}
  \item{weights}{relative weights of the observations.}
  \item{objective}{value of the objective function at the estimates.}
  \item{method}{\code{"scoring"} or \code{"optim"}, the method which gave
    the estimates.}
  \item{iterations}{number of iterations of the scoring algorithm.}
  \item{converged}{logical, whether the algorithm converged.}
  \item{x, y}{the model matrix and the logarithm of the response.}
\code{coef} returns the regression coefficients followed by the shape
parameter, in the order of \code{vcov}.
}
\references{
Martín, N. (2026). The scale of the response in minimum density power
divergence estimation for log-location-scale regression models. Preprint,
Zenodo. \doi{10.5281/zenodo.XXXXXXXX}
}
\seealso{
\code{\link{wald_test}}, \code{\link{wald_shape}}, \code{\link{dpd_constants}}.
}
\examples{
## Insulating fluid data, Weibull model with the inverse power law
fit0 <- mdpde(time ~ log(voltage), data = fluid, family = "weibull", lambda = 0.5)
summary(fit0)

## the same estimator in the original scale
fit1 <- mdpde(time ~ log(voltage), data = fluid, family = "weibull", lambda = 0.5,
              scale = 1)
rbind("c = 0" = coef(fit0), "c = 1" = coef(fit1))

## estimated median time to breakdown at 20 kV
predict(fit0, newdata = data.frame(voltage = 20), type = "quantile")

## single sample, lognormal distribution
mdpde(days ~ 1, data = mice, family = "lognormal", lambda = 0.2)
}
\keyword{regression}
\keyword{robust}
