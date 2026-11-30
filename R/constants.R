## Constants of the asymptotic distribution. They depend on the density g,
## on lambda and on ratio = c / beta, through kappa = lambda * ratio.
dpd_constants <- function(family, lambda, ratio = 0) {
  fam <- .family_name(family); f <- .families[[fam]]
  if (!is.numeric(lambda) || length(lambda) != 1 || !is.finite(lambda) || lambda < 0)
    stop("'lambda' must be a non-negative number")
  if (!is.numeric(ratio) || length(ratio) != 1 || !is.finite(ratio))
    stop("'ratio' must be a number")
  kap <- lambda * ratio
  r1 <- function(z) f$psi(z)
  r2 <- function(z) 1 - z * f$psi(z)
  ## integral of h(z) g^(1 + t)(z) exp(-k z)
  mom <- function(t, k, h) {
    cuts <- .cuts(fam, 1 + t, k)
    if (is.null(cuts)) return(NA_real_)
    .integral(function(z) h(z) * exp((1 + t) * f$logg(z) - k * z), cuts)
  }
  Amat <- function(t, k) {
    a11 <- mom(t, k, function(z) r1(z)^2)
    a12 <- mom(t, k, function(z) r1(z) * r2(z))
    a22 <- mom(t, k, function(z) r2(z)^2)
    matrix(c(a11, a12, a12, a22), 2, 2)
  }
  A  <- Amat(lambda, kap)
  A2 <- Amat(2 * lambda, 2 * kap)
  a  <- if (lambda == 0) c(0, 0) else c(mom(lambda, kap, r1), mom(lambda, kap, r2))
  ok <- all(is.finite(c(A, A2, a)))
  Sigma <- matrix(NA_real_, 2, 2)
  if (ok) {
    Ai <- solve(A)
    Sigma <- Ai %*% (A2 - tcrossprod(a)) %*% Ai
    Sigma <- (Sigma + t(Sigma)) / 2
  }
  nm <- c("location", "shape")
  dimnames(A) <- dimnames(A2) <- dimnames(Sigma) <- list(nm, nm)
  names(a) <- nm
  list(family = fam, lambda = lambda, ratio = ratio, A = A, a = a, A2 = A2,
       Sigma = Sigma,
       kappa_g = if (ok && ratio == 0) A2[1, 1] / A[1, 1]^2 else NA_real_,
       exists = ok)
}

## Constant of the asymptotic variance-covariance matrix of the slopes on
## the logarithmic scale.
kappa_g <- function(family, lambda) {
  vapply(lambda, function(l) dpd_constants(family, l, 0)$kappa_g, numeric(1))
}

## Ratios between the asymptotic variances of the minimum DPD estimators
## and the ones of the MLE, and asymptotic correlation, for the single
## sample. They depend on the scale c and on the shape parameter beta only
## through ratio = c / beta.
dpd_efficiency <- function(family, lambda, ratio = 0) {
  S  <- dpd_constants(family, lambda, ratio)
  S0 <- dpd_constants(family, 0, 0)
  out <- c(location = S$Sigma[1, 1] / S0$Sigma[1, 1],
           shape = S$Sigma[2, 2] / S0$Sigma[2, 2],
           correlation = S$Sigma[1, 2] / sqrt(S$Sigma[1, 1] * S$Sigma[2, 2]),
           slope = if (ratio == 0) S$kappa_g / S0$kappa_g else NA_real_)
  out
}
