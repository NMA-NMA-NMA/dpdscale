\name{jkrain}
\alias{jkrain}
\docType{data}
\title{December Rainfall in Jammu and Kashmir}
\description{
Monthly rainfall of December in the meteorological subdivision Jammu and
Kashmir of India, 63 values of the years 1951 to 2014 in the order of the
source file. One of the values is zero, and it has to be excluded before
fitting a distribution for positive data.
}
\usage{jkrain}
\format{
A data frame with 63 observations and the variable
  \describe{
    \item{rainfall}{rainfall of the month, in mm.}
  }
}
\source{
India Meteorological Department, Sub Divisional Monthly Rainfall from 1901
to 2017, Open Government Data Platform India, \verb{https://www.data.gov.in}.
}
\examples{
pos <- subset(jkrain, rainfall > 0)
f0 <- mdpde(rainfall ~ 1, data = pos, family = "weibull", lambda = 0.5, scale = 0)
f1 <- mdpde(rainfall ~ 1, data = pos, family = "weibull", lambda = 0.5, scale = 1)
c("c = 0" = f0$shape, "c = 1" = f1$shape)
}
\keyword{datasets}
