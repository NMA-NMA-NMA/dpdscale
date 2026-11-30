## Check of the boundedness of the influence function of the minimum DPD
## estimator of the Weibull shape parameter computed in the original scale.
##
## What this script does
## ---------------------
## The influence function of the minimum DPD estimator with tuning
## parameter alpha is, at the point x,
##
##     IF(x) = J^{-1} [ u(x) f^alpha(x) - xi ],
##
## where u is the score function, f the density function, and J and xi are
## a matrix and a vector which do not depend on x. Therefore the influence
## function is a bounded function of x if and only if the product
## u(x) f^alpha(x) is bounded.
##
## Hazra and Ghosh (2024, Sankhya B, Section 3.4) state that the influence
## functions of the minimum DPD estimators of the exponential, gamma,
## lognormal and Weibull distributions are bounded for every alpha > 0, and
## they illustrate it for the Weibull distribution with shape parameter 5.
##
## The script evaluates the product u(x) f^alpha(x) for the SHAPE parameter
## of the Weibull distribution at points x closer and closer to zero, for
## several values of the shape parameter. The score function is the one of
## their own code (function J.K.mdpde.weibull of robustrainfall.R), with
## their parametrization: shape a and rate b, density
##     f(x) = a b (b x)^(a - 1) exp(-(b x)^a).
##
## What is expected
## ----------------
## Near zero the score behaves as log(b x) and f^alpha(x) as
## (b x)^(alpha (a - 1)), so that the product behaves as
##     (b x)^(-alpha (1 - a)) log(b x).
## If a > 1 it tends to zero (bounded influence function). If a <= 1 it is
## not bounded. The first table below should therefore show values which
## grow without limit in the columns a = 0.8 and a = 1, and which tend to
## zero in the columns a = 1.5 and a = 5.
##
## No packages are required.

## Score of the shape parameter multiplied by f^alpha
term.weibull <- function(x, a, b = 1, alpha = 0.5) {
  u1 <- 1 / a + log(b * x) - (b * x)^a * log(b * x)      # score of the shape a
  u1 * dweibull(x, shape = a, scale = 1 / b)^alpha        # weight f^alpha
}

x <- 10^-seq(2, 12, by = 2)                 # points approaching zero
shapes <- c(0.8, 1, 1.5, 5)

for (alpha in c(0.2, 0.5, 1)) {
  tab <- sapply(shapes, function(a) term.weibull(x, a, alpha = alpha))
  dimnames(tab) <- list(paste0("x = 1e-", seq(2, 12, by = 2)), paste0("a = ", shapes))
  cat("\nWeibull, score of the shape parameter times f^alpha, alpha =", alpha, "\n")
  print(round(tab, 4))
}

## The same check for large x, where the product tends to zero for every
## shape parameter (the influence function is bounded on that side).
x.large <- c(5, 10, 20, 50, 100)
tab <- sapply(shapes, function(a) term.weibull(x.large, a, alpha = 0.5))
dimnames(tab) <- list(paste0("x = ", x.large), paste0("a = ", shapes))
cat("\nWeibull, large x, alpha = 0.5 (all the columns should tend to zero)\n")
print(signif(tab, 3))

## The same phenomenon for the shape parameter of the gamma distribution,
## whose score also contains log(x): u1 = log(b) - digamma(a) + log(x).
term.gamma <- function(x, a, b = 1, alpha = 0.5) {
  u1 <- log(b) - digamma(a) + log(x)
  u1 * dgamma(x, shape = a, rate = b)^alpha
}
tab <- sapply(c(0.8, 1, 1.5, 5), function(a) term.gamma(x, a))
dimnames(tab) <- list(paste0("x = 1e-", seq(2, 12, by = 2)), paste0("a = ", c(0.8, 1, 1.5, 5)))
cat("\nGamma, score of the shape parameter times f^alpha, alpha = 0.5\n")
print(round(tab, 4))

## Summary printed at the end
ok <- function(v) abs(v[length(v)]) > abs(v[1])           # grows towards zero?
res <- sapply(shapes, function(a) ok(term.weibull(x, a, alpha = 0.5)))
cat("\nSummary for the Weibull distribution, alpha = 0.5:\n")
for (i in seq_along(shapes))
  cat("  shape a =", shapes[i], ":",
      if (res[i]) "the product grows as x tends to zero (influence function NOT bounded)\n"
      else "the product tends to zero (influence function bounded near zero)\n")
