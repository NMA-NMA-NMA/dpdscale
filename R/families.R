## Densities g of the standardized logarithm of the response.
## logg: logarithm of g; psi = -g'/g; cdf and qf: distribution and quantile
## functions; med and mad: median and median absolute deviation of g.
## In the extreme value density z is truncated at 50 inside the
## exponentials to avoid Inf * 0.
.families <- list(
  weibull = list(
    logg = function(z) z - exp(pmin(z, 50)),
    psi  = function(z) exp(pmin(z, 50)) - 1,
    cdf  = function(z) -expm1(-exp(z)),
    qf   = function(p) log(-log1p(-p)),
    med  = log(log(2)), mad = 1 / 1.3037),
  lognormal = list(
    logg = function(z) dnorm(z, log = TRUE),
    psi  = function(z) z,
    cdf  = function(z) pnorm(z),
    qf   = function(p) qnorm(p),
    med  = 0, mad = qnorm(0.75)),
  loglogistic = list(
    logg = function(z) dlogis(z, log = TRUE),
    psi  = function(z) tanh(z / 2),
    cdf  = function(z) plogis(z),
    qf   = function(p) qlogis(p),
    med  = 0, mad = log(3)))

.family_name <- function(family) {
  if (!is.character(family) || length(family) < 1)
    stop("'family' must be \"weibull\", \"lognormal\" or \"loglogistic\"")
  family <- tolower(family[1])
  short <- c(wei = "weibull", lno = "lognormal", llo = "loglogistic")
  if (family %in% names(short)) family <- short[[family]]
  if (!family %in% names(.families))
    stop("'family' must be \"weibull\", \"lognormal\" or \"loglogistic\"")
  family
}

## Limits of integration for the integral of h(z) g^e(z) exp(-kap z), with
## h of polynomial growth. NULL when the integral is not finite.
.cuts <- function(fam, e, kap) {
  if (fam == "lognormal") return(-kap / e + c(-12, 0, 12))
  rl <- e - kap
  if (rl <= 0) return(NULL)
  if (fam == "weibull") return(c(-60 / min(rl, 1), -10, 6))
  rr <- e + kap
  if (rr <= 0) return(NULL)
  c(-80 / min(rl, 1), 0, 80 / min(rr, 1))
}

.integral <- function(h, cuts) {
  s <- 0
  for (j in seq_len(length(cuts) - 1))
    s <- s + integrate(h, cuts[j], cuts[j + 1], rel.tol = 1e-10,
                       subdivisions = 2000L, stop.on.error = FALSE)$value
  s
}

## Logarithm of the integral of g^(1 + lambda)(z) exp(-kap z), in closed
## form. NA when the integral is not finite.
.logM <- function(fam, lambda, kap) {
  if (fam == "weibull") {
    a <- 1 + lambda - kap
    if (a <= 0) return(NA_real_)
    return(lgamma(a) - a * log(1 + lambda))
  }
  if (fam == "lognormal")
    return(-(lambda / 2) * log(2 * pi) - 0.5 * log(1 + lambda) +
             kap^2 / (2 * (1 + lambda)))
  a <- 1 + lambda - kap; b <- 1 + lambda + kap
  if (a <= 0 || b <= 0) return(NA_real_)
  lbeta(a, b)
}
