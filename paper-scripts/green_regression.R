## Stress fatigue data of Green (1984, JRSS B 46, Table 2; from Wright,
## Green and Braiden, 1982): fracture stress (MN m^-2) of 60 specimens of
## tungsten carbide at five stress rates, 12 specimens at each, no censoring.
## Model: log stress_i = g0 + g1 log rate_i + eps_i / beta, eps_i with the
## extreme value density (Weibull regression). Minimum DPD estimators on
## the logarithmic scale (cc = 0) and on the original scale (cc = 1).
## Purpose: example of contrast in which the shape is large (about 10) and
## the two scales are expected to give almost the same results.
## tau is the tuning parameter (tau = 0 is the MLE). No packages required.

green <- list(
  "0.1"  = c(1676, 2213, 2283, 2297, 2320, 2412, 2491, 2527, 2599, 2693, 2804, 2861),
  "1"    = c(1895, 1908, 2178, 2299, 2381, 2422, 2441, 2458, 2476, 2528, 2560, 2970),
  "10"   = c(2271, 2357, 2458, 2536, 2705, 2783, 2790, 2827, 2837, 2875, 2887, 2899),
  "100"  = c(1997, 2068, 2076, 2325, 2384, 2752, 2799, 2845, 2899, 2922, 3098, 3162),
  "1000" = c(2540, 2544, 2606, 2690, 2863, 3007, 3024, 3068, 3126, 3156, 3176, 3685))
stress <- unlist(green, use.names = FALSE)
rate <- rep(as.numeric(names(green)), lengths(green))
y <- log(stress); x <- log(rate); n <- length(y)
xc <- x - mean(x); my <- mean(y)          # centred, for the optimisation only

## Refined minimisation: BFGS, then Nelder-Mead and BFGS again with a much
## smaller tolerance. BFGS alone can stop before the minimum, because the
## objective function is very flat in some directions (found with the
## insulating fluid data on 26 November 2026).
refined <- function(s, fn, ...) {
  op <- function(s, method, maxit) optim(s, fn, ..., method = method,
                                         control = list(maxit = maxit, reltol = 1e-15))
  op(op(op(s, "BFGS", 1000)$par, "Nelder-Mead", 20000)$par, "BFGS", 2000)
}
obj <- function(par, t, y, tau, cc) {
  mu <- par[1] + par[2] * t; beta <- exp(par[3]); z <- beta * (y - mu)
  if (tau == 0) return(-mean(log(beta) + z - exp(z)))
  a <- 1 + tau - cc * tau / beta
  if (a <= 0) return(1e10)
  mean(beta^tau * exp(-cc * tau * mu) * gamma(a) / (1 + tau)^a -
         (1 + 1 / tau) * (beta * exp(z - exp(z)))^tau * exp(-cc * tau * y))
}
## Returns c(g0, g1, beta) for the model with the uncentred log rate. The
## minimum DPD estimators start from the MLE and from least squares, and the
## solution with the smallest objective function is kept.
fit <- function(tau, cc) {
  ls <- lm.fit(cbind(1, xc), y - my)
  s.ls <- c(unname(ls$coefficients), log(1 / sd(ls$residuals)))
  run <- function(s) refined(s, obj, t = xc, y = y - my, tau = tau, cc = cc)
  if (tau == 0) o <- run(s.ls) else {
    o1 <- run(fit(0, 0)$raw); o2 <- run(s.ls)
    o <- if (o1$value <= o2$value) o1 else o2
  }
  list(par = c(o$par[1] + my - o$par[2] * mean(x), o$par[2], exp(o$par[3])), raw = o$par)
}
kappa <- function(tau) {
  A <- function(u) gamma(u + 3) / (1 + u)^(u + 3) - 2 * gamma(u + 2) / (1 + u)^(u + 2) +
    gamma(u + 1) / (1 + u)^(u + 1)
  A(2 * tau) / A(tau)^2
}

cat("\nPublished by Green (Table 3), maximum likelihood: 7.8667, 0.021867 and\n",
    "scale 0.10594 (beta = 9.439).\n")
settings <- list(c(0, 0), c(0.2, 0), c(0.2, 1), c(0.5, 0), c(0.5, 1))
tab <- NULL; wmin <- NULL
for (s in settings) {
  f <- fit(s[1], s[2])$par
  z <- f[3] * (y - f[1] - f[2] * x)
  w <- exp(s[1] * (z - exp(z))) * exp(-s[2] * s[1] * y); w <- w / max(w)
  ## standard error of g1 from the regression proposition, valid for cc = 0
  se <- if (s[2] == 0) sqrt(kappa(s[1]) / (f[3]^2 * sum(xc^2))) else NA
  ## median stress at the rate 1 (log rate 0)
  med <- exp(f[1]) * log(2)^(1 / f[3])
  tab <- rbind(tab, c(tau = s[1], c = s[2], g0 = f[1], g1 = f[2], se.g1 = se,
                      W.g1 = (f[2] / se)^2, beta = f[3], scale = 1 / f[3],
                      median.rate1 = med, smallest.weight = min(w)))
}
cat("\nTable. Estimates in the two scales. se.g1 and W.g1 (test of g1 = 0,\n",
    "chi-square with 1 d.f.) are given for the logarithmic scale only.\n")
print(round(tab, 5))
cat("\nLargest relative difference between the scales (c = 1 against c = 0):\n")
for (tau in c(0.2, 0.5)) {
  a <- tab[tab[, "tau"] == tau & tab[, "c"] == 0, c("g1", "beta", "median.rate1")]
  b <- tab[tab[, "tau"] == tau & tab[, "c"] == 1, c("g1", "beta", "median.rate1")]
  cat("tau =", tau, ":", round(100 * (b - a) / a, 3), "(% in g1, beta, median)\n")
}
cat("\nFive smallest weights, tau = 0.5, in each scale (rate, stress, weight).\n")
for (cc in c(0, 1)) {
  f <- fit(0.5, cc)$par; z <- f[3] * (y - f[1] - f[2] * x)
  w <- exp(0.5 * (z - exp(z))) * exp(-cc * 0.5 * y); w <- w / max(w); o <- order(w)[1:5]
  cat("Scale c =", cc, "\n")
  print(data.frame(rate = rate[o], stress = stress[o], weight = round(w[o], 4)))
}
