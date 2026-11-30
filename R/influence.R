## Influence function of the minimum DPD estimator of (mu, beta) for the
## single sample in the scale c, expression (eq-if) of the article:
##   IF(x) = D^{-1}(beta) A^{-1}(kappa) [ r(z) g^lambda(z) exp(-kappa z) - a(kappa) ],
## with z = beta (log x - mu) and kappa = c lambda / beta.
influence_function <- function(x, family, shape, lambda, scale = 0, location = 0) {
  fam <- .family_name(family); f <- .families[[fam]]
  if (!is.numeric(x) || any(!is.finite(x)) || any(x <= 0))
    stop("'x' must contain positive numbers")
  if (!is.numeric(shape) || length(shape) != 1 || shape <= 0)
    stop("'shape' must be a positive number")
  if (!is.numeric(lambda) || length(lambda) != 1 || lambda <= 0)
    stop("'lambda' must be a positive number")
  kap <- scale * lambda / shape
  cst <- dpd_constants(fam, lambda, scale / shape)
  if (!cst$exists)
    stop("the matrices of the asymptotic distribution are not finite for these values")
  z <- shape * (log(x) - location)
  w <- exp(lambda * f$logg(z) - kap * z)
  psi <- f$psi(z)
  U <- rbind(psi * w - cst$a[1], (1 - z * psi) * w - cst$a[2])
  out <- t(c(1 / shape, shape) * solve(cst$A, U))
  colnames(out) <- c("location", "shape")
  out
}

## Boundedness of the influence function, Proposition 3.6 of the article.
## NA for negative scales with the Weibull and log-logistic families, a
## case which is not studied there.
if_bounded <- function(family, shape, scale = 0) {
  fam <- .family_name(family)
  if (!is.numeric(shape) || any(shape <= 0)) stop("'shape' must be positive")
  if (scale == 0 || fam == "lognormal") return(rep(TRUE, length(shape)))
  if (scale < 0) return(rep(NA, length(shape)))
  shape > scale
}
