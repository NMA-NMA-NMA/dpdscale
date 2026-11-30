## Pending checks of the article "The scale of the response in minimum
## density power divergence estimation for log-location-scale regression
## models". Each part prints what is being checked and what is expected.
##
##   Part 1. Insulating fluid data: distance d of the probability plot and
##           proportion of the weight below the median time (the numbers
##           printed inside the two new figures of the example).
##   Part 2. Equivariance of the estimators of the regression model and
##           invariance of the Wald-type statistic (two statements of
##           Section 4 which have not been checked numerically).
##   Part 3. Size of the Wald-type tests of Section 4 with a continuous
##           explanatory variable (simulation which the article lacks).
##
## tau is the tuning parameter of the DPD (tau = 0 is the MLE) and cc the
## scale (cc = 0 logarithmic, cc = 1 original). No packages are required.
## Parts 1 and 2 take a few seconds. Part 3 takes several minutes.

## ---------------------------------------------------- common functions
## Model: log X_i = g0 + g1 t_i + eps_i / beta. fam = "wei" (extreme value
## density) or "lno" (normal density, beta = 1 / sigma).
obj.reg <- function(par, t, y, tau, cc, fam) {
  mu <- par[1] + par[2] * t; beta <- exp(par[3]); z <- beta * (y - mu)
  if (fam == "wei") {
    if (tau == 0) return(-mean(log(beta) + z - exp(z)))
    a <- 1 + tau - cc * tau / beta
    if (a <= 0) return(1e10)
    return(mean(beta^tau * exp(-cc * tau * mu) * gamma(a) / (1 + tau)^a -
                  (1 + 1 / tau) * (beta * exp(z - exp(z)))^tau * exp(-cc * tau * y)))
  }
  if (tau == 0) return(mean(-log(beta) + z^2 / 2))
  k <- (2 * pi)^(-tau / 2) * beta^tau
  mean(k * exp(-cc * tau * mu + cc^2 * tau^2 / (2 * (1 + tau) * beta^2)) / sqrt(1 + tau) -
         (1 + 1 / tau) * k * exp(-tau * z^2 / 2 - cc * tau * y))
}
## Returns c(g0, g1, beta). No centring of y is used here, so that the
## transformations of Part 2 are applied to exactly the same procedure.
## Refined minimisation: BFGS, then Nelder-Mead and BFGS again with a much
## smaller tolerance. BFGS alone can stop before the minimum, because the
## objective function is very flat in some directions (found with the
## insulating fluid data on 26 November 2026).
refined <- function(s, fn, ...) {
  op <- function(s, method, maxit) optim(s, fn, ..., method = method,
                                         control = list(maxit = maxit, reltol = 1e-15))
  op(op(op(s, "BFGS", 1000)$par, "Nelder-Mead", 20000)$par, "BFGS", 2000)
}
REFINE <- TRUE   # Parts 1 and 2 with the refined minimisation
fit.reg <- function(t, y, tau, cc, fam) {
  run <- function(s) try(if (REFINE) refined(s, obj.reg, t = t, y = y, tau = tau, cc = cc,
                                             fam = fam) else
    optim(s, obj.reg, t = t, y = y, tau = tau, cc = cc, fam = fam,
          method = "BFGS", control = list(maxit = 1000, reltol = 1e-13)), silent = TRUE)
  ls <- lm.fit(cbind(1, t), y)
  s.ls <- c(unname(ls$coefficients), log(1 / sd(ls$residuals)))
  if (tau == 0) {
    cand <- list(run(s.ls))
  } else {
    o0 <- run(s.ls)                                  # MLE-type start
    s.ml <- fit.reg(t, y, 0, 0, fam)
    cand <- list(o0, run(c(s.ml[1:2], log(s.ml[3]))))
  }
  ok <- sapply(cand, function(o) !inherits(o, "try-error") && is.finite(o$value))
  if (!any(ok)) return(rep(NA, 3))
  cand <- cand[ok]
  o <- cand[[which.min(sapply(cand, function(o) o$value))]]
  c(o$par[1], o$par[2], exp(o$par[3]))
}
## kappa_g(tau) and Sigma_{tau,22} on the logarithmic scale
kappa <- function(tau, fam) {
  if (fam == "lno") return((1 + tau^2 / (1 + 2 * tau))^(3 / 2))
  A <- function(u) gamma(u + 3) / (1 + u)^(u + 3) - 2 * gamma(u + 2) / (1 + u)^(u + 2) +
    gamma(u + 1) / (1 + u)^(u + 1)
  A(2 * tau) / A(tau)^2
}
sigma22 <- function(tau, fam) {
  if (fam == "lno")
    return((1 + tau)^5 / (tau^2 + 2)^2 *
             ((4 * tau^2 + 2) / (1 + 2 * tau)^(5 / 2) - tau^2 / (1 + tau)^3))
  int <- function(f) integrate(f, -60, -10, rel.tol = 1e-10)$value +
    integrate(f, -10, 6, rel.tol = 1e-10)$value
  r <- function(z, i) if (i == 1) exp(z) - 1 else 1 + z * (1 - exp(z))
  g <- function(z) exp(z - exp(z))
  A <- function(u) matrix(sapply(1:2, function(i) sapply(1:2, function(j)
    int(function(z) r(z, i) * r(z, j) * g(z)^(1 + u)))), 2, 2)
  a <- sapply(1:2, function(i) int(function(z) r(z, i) * g(z)^(1 + tau)))
  Ai <- solve(A(tau))
  (Ai %*% (A(2 * tau) - tcrossprod(a)) %*% Ai)[2, 2]
}

## ------------------------------------------------------------ data
fluid <- list(
  "26" = c(5.79, 1579.52, 2323.7),
  "28" = c(68.85, 426.07, 110.29, 108.29, 1067.6),
  "30" = c(17.05, 22.66, 21.02, 175.88, 139.07, 144.12, 20.46, 43.40, 194.90, 47.30, 7.74),
  "32" = c(0.40, 82.85, 9.88, 89.29, 215.10, 2.75, 0.79, 15.93, 3.91, 0.27, 0.69, 100.58,
           27.80, 13.95, 53.24),
  "34" = c(0.96, 4.15, 0.19, 0.78, 8.01, 31.75, 7.35, 6.50, 8.27, 33.91, 32.52, 3.16, 4.85,
           2.78, 4.67, 1.31, 12.06, 36.71, 72.89),
  "36" = c(1.97, 0.59, 2.58, 1.69, 2.71, 25.50, 0.35, 0.99, 3.99, 3.67, 2.07, 0.96, 5.35,
           2.90, 13.77),
  "38" = c(0.47, 0.73, 1.40, 0.74, 0.39, 1.13, 0.09, 2.38))
time <- unlist(fluid, use.names = FALSE)
volt <- rep(as.numeric(names(fluid)), lengths(fluid))
y <- log(time); t <- log(volt) - mean(log(volt)); n <- length(y)

## ============================================================ Part 1
cat("\n===== Part 1. Insulating fluid data: diagnostics of the three fits =====\n")
cat("Expected (preliminary values): d = 0.0223 (MLE), 0.0371 (c = 1), 0.0173 (c = 0);\n",
    "weight below the median time: 84% (c = 1), 49% (c = 0).\n")
fits <- list(MLE = fit.reg(t, y, 0, 0, "wei"), "c = 1" = fit.reg(t, y, 0.5, 1, "wei"),
             "c = 0" = fit.reg(t, y, 0.5, 0, "wei"))
p <- (1:n - 0.5) / n
tab1 <- t(sapply(names(fits), function(k) {
  f <- fits[[k]]; z <- f[3] * (y - f[1] - f[2] * t)
  d <- mean(abs(p - (1 - exp(-exp(sort(z))))))
  cc <- c(MLE = NA, "c = 1" = 1, "c = 0" = 0)[[k]]
  share <- NA; wmax5 <- NA
  if (!is.na(cc)) {
    w <- exp(0.5 * (z - exp(z))) * exp(-cc * 0.5 * y); w <- w / max(w)
    share <- sum(w[time < median(time)]) / sum(w)
    wmax5 <- max(w[order(time, decreasing = TRUE)[1:5]])
  }
  c(gamma1 = f[2], beta = f[3], d = d, weight.below.median = share,
    largest.weight.5.longest.times = wmax5)
}))
print(round(tab1, 4))

## ============================================================ Part 2
cat("\n===== Part 2. Equivariance and invariance in the regression model =====\n")
W <- function(f, tau) n * f[3]^2 * f[2]^2 * mean(t^2) / kappa(tau, "wei")
a <- 3; b <- 2; u <- c(0.5, 2)
cat("\n2a. Power transformation x -> a x^b (a = 3, b = 2), that is, y -> log(a) + b y.\n",
    "    Expected on the logarithmic scale: g0 -> log(a) + b g0, g1 -> b g1,\n",
    "    beta -> beta / b, and the Wald-type statistic of g1 = 0 does not change.\n",
    "    In the original scale the three equalities should fail, and the estimates\n",
    "    should coincide with the row obtained from the scale c * b = 2.\n")
for (cc in c(0, 1)) {
  f  <- fit.reg(t, y, 0.5, cc, "wei")
  f2 <- fit.reg(t, log(a) + b * y, 0.5, cc, "wei")
  out <- rbind("transformed data" = c(f2, W(f2, 0.5)),
               "predicted"        = c(log(a) + b * f[1], b * f[2], f[3] / b, W(f, 0.5)))
  if (cc > 0) {
    ## general statement: the estimator in the scale c with the transformed
    ## data is the transformed estimator of the scale c * b
    fb <- fit.reg(t, y, 0.5, cc * b, "wei")
    out <- rbind(out, "from the scale c * b" = c(log(a) + b * fb[1], b * fb[2], fb[3] / b,
                                                  W(fb, 0.5)))
  }
  colnames(out) <- c("g0", "g1", "beta", "Wald")
  cat("\n    Scale c =", cc, "\n"); print(round(out, 4))
}
cat("\n2b. Regression shift y -> y + g0* + g1* t with (g0*, g1*) = (0.5, 2).\n",
    "    Expected on the logarithmic scale: (g0, g1) -> (g0, g1) + (0.5, 2), beta unchanged.\n",
    "    In the original scale the equalities should fail.\n")
for (cc in c(0, 1)) {
  f  <- fit.reg(t, y, 0.5, cc, "wei")
  f2 <- fit.reg(t, y + u[1] + u[2] * t, 0.5, cc, "wei")
  out <- rbind("transformed data" = f2, "predicted" = c(f[1] + u[1], f[2] + u[2], f[3]))
  colnames(out) <- c("g0", "g1", "beta")
  cat("\n    Scale c =", cc, "\n"); print(round(out, 4))
}

## The simulation uses the plain BFGS: the refinement would multiply the
## computing time and does not matter for rejection frequencies.
REFINE <- FALSE
## ============================================================ Part 3
cat("\n===== Part 3. Size of the Wald-type tests, continuous explanatory variable =====\n")
cat("Model with g0 = 0.5, g1 = 1, beta = 1.5 and t_i uniform on (0, 1), fixed.\n",
    "Tests of the true values g1 = 1 and beta = 1.5 at the nominal size 0.05,\n",
    "on the logarithmic scale. Expected: proportions of rejections close to 0.05.\n")
set.seed(2026)
M <- 1000; crit <- qchisq(0.95, 1)
tab3 <- NULL
for (fam in c("wei", "lno")) for (nn in c(50, 100, 200)) {
  tt <- runif(nn); tt <- tt - mean(tt); S <- mean(tt^2)
  for (tau in c(0, 0.2, 0.5)) {
    k <- kappa(tau, fam); s22 <- sigma22(tau, fam)
    r <- replicate(M, {
      eps <- if (fam == "wei") log(rexp(nn)) else rnorm(nn)
      f <- fit.reg(tt, 0.5 + tt + eps / 1.5, tau, 0, fam)
      c(nn * f[3]^2 * (f[2] - 1)^2 * S / k > crit,
        nn * (f[3] - 1.5)^2 / (f[3]^2 * s22) > crit)
    })
    tab3 <- rbind(tab3, data.frame(family = fam, n = nn, tau = tau,
                                   size.slope = mean(r[1, ], na.rm = TRUE),
                                   size.shape = mean(r[2, ], na.rm = TRUE),
                                   failures = sum(is.na(r[1, ]))))
  }
}
print(tab3, row.names = FALSE)
