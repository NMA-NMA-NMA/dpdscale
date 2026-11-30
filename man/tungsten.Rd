\name{tungsten}
\alias{tungsten}
\docType{data}
\title{Fracture Stress of a Tungsten Carbide Alloy}
\description{
Fracture stresses of 60 specimens of a tungsten carbide alloy tested at five
stress rates, twelve specimens at each rate, without censoring.
}
\usage{tungsten}
\format{
A data frame with 60 observations and the variables
  \describe{
    \item{rate}{stress rate, in MN per square metre and second.}
    \item{stress}{fracture stress, in MN per square metre.}
  }
}
\source{
Green, P. J. (1984). Iteratively reweighted least squares for maximum
likelihood estimation, and some robust and resistant alternatives.
\emph{Journal of the Royal Statistical Society, Series B}, 46, 149--192.
Table 2. The data are taken there from Wright, Green and Braiden (1982).
}
\examples{
mdpde(stress ~ log(rate), data = tungsten, family = "weibull", lambda = 0.5)
}
\keyword{datasets}
