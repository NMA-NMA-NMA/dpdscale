\name{mice}
\alias{mice}
\docType{data}
\title{Lifetimes of Mice}
\description{
Lifetimes of 38 mice, used by Boudt, Caliskan and Croux (2011) to illustrate
robust estimators of the Weibull parameters. The tenth observation, 337, is
kept as it is recorded. According to that reference it is a recording error
for 557.
}
\usage{mice}
\format{
A data frame with 38 observations and the variable
  \describe{
    \item{days}{lifetime, in days.}
  }
}
\source{
Hoel, D. G. (1972). A representation of mortality data by competing risks.
\emph{Biometrics}, 28, 475--488.

Boudt, K., Caliskan, D. and Croux, C. (2011). Robust explicit estimators of
Weibull parameters. \emph{Metrika}, 73, 187--209.
}
\examples{
mdpde(days ~ 1, data = mice, family = "weibull", lambda = 0.5)
}
\keyword{datasets}
