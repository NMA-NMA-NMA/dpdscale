\name{fluid}
\alias{fluid}
\docType{data}
\title{Times to Breakdown of an Insulating Fluid}
\description{
Times to breakdown of 76 specimens of an insulating fluid tested at seven
voltages, without censoring.
}
\usage{fluid}
\format{
A data frame with 76 observations and the variables
  \describe{
    \item{voltage}{voltage of the test, in kV, between 26 and 38.}
    \item{time}{time to breakdown, in minutes.}
  }
}
\source{
Nelson, W. (1990). \emph{Accelerated Testing: Statistical Models, Test Plans
and Data Analyses}. Wiley, New York. Table 3.1.
}
\examples{
mdpde(time ~ log(voltage), data = fluid, family = "weibull", lambda = 0.5)
}
\keyword{datasets}
