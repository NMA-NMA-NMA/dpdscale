\name{rainfall}
\alias{rainfall}
\docType{data}
\title{Monthly Rainfall of the Meteorological Subdivisions of India}
\description{
Monthly rainfall, in mm, of the 36 meteorological subdivisions of India from
1901 to 2017, prepared by the India Meteorological Department. The article
uses the years 1951 to 2014, and for each subdivision and month it excludes
the zeros and fits the series with at least 30 positive values, which gives
420 series.
}
\usage{rainfall}
\format{
A data frame with 4188 rows, one for each subdivision and year, and the
variables
  \describe{
    \item{SUBDIVISION}{name of the meteorological subdivision, in capital
      letters, as in the source file. The subdivision Marathwada is written
      \code{"MATATHWADA"} there.}
    \item{YEAR}{year.}
    \item{JAN, FEB, MAR, APR, MAY, JUN, JUL, AUG, SEP, OCT, NOV, DEC}{rainfall
      of the month, in mm. Missing values are \code{NA}.}
  }
Between 1951 and 2014 every subdivision has 64 years except Arunachal
Pradesh, which has 61. The annual and seasonal totals of the source file are
not included. The names of the variables are the ones of the source file, so that the
scripts of the article, in the folder \code{paper-scripts} of the source
repository of the package, can use this data set instead of reading the file.
}
\source{
India Meteorological Department, Ministry of Earth Sciences. Sub Divisional
Monthly Rainfall from 1901 to 2017. Open Government Data Platform India,
\verb{https://www.data.gov.in/resource/sub-divisional-monthly-rainfall-1901-2017}.
Published under the Government Open Data License - India,
\verb{https://data.gov.in/government-open-data-license-india}.

The values are the ones of the copy of that resource used in the article.
}
\seealso{
\code{\link{jkrain}}, the December series of Jammu and Kashmir.
}
\examples{
d <- subset(rainfall, YEAR >= 1951 & YEAR <= 2014)
months <- c("JAN", "FEB", "MAR", "APR", "MAY", "JUN", "JUL", "AUG", "SEP",
            "OCT", "NOV", "DEC")
## number of series with at least 30 positive values
npos <- sapply(months, function(m)
  tapply(d[[m]], d$SUBDIVISION, function(x) sum(!is.na(x) & x > 0)))
sum(npos >= 30)

## Weibull regression on the year, in decades, for one series
s <- subset(d, SUBDIVISION == "ARUNACHAL PRADESH" & !is.na(JUL) & JUL > 0)
s$decade <- (s$YEAR - mean(s$YEAR)) / 10
fit <- mdpde(JUL ~ decade, data = s, family = "weibull", lambda = 0.5)
summary(fit)
wald_test(fit)
}
\keyword{datasets}
