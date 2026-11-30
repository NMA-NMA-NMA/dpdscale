## Simulations asked on 26 November 2026 for the article "The scale of the
## response in minimum density power divergence estimation for
## log-location-scale regression models".
##
##   Part A. Sizes of the Wald-type tests of the slope and of the shape
##           parameter with a continuous explanatory variable, as in the
##           table tbl-wald-cont of the article, with M.A replications
##           (10000 instead of 1000).
##   Part B. Size and power of the Wald-type test of the slope when a
##           proportion of the observations is contaminated.
##
## Model: log X_i = g0 + g1 t_i + eps_i / beta, g0 = 0.5, beta = 1.5, t_i
## generated once from the uniform distribution on (0, 1) and centred.
## fam = "wei" (extreme value density) or "lno" (normal density). Only the
## logarithmic scale is used. tau is the tuning parameter (tau = 0, MLE).
## No packages and no external files are required.
##
## Time: Part A is about ten times the Part 3 of checks_pending.R. To try
## the script first, set M.A <- 1000 and M.B <- 500.
M.A <- 10000
M.B <- 2000

obj.reg <- function(par, t, y, tau, fam) {
  mu <- par[1] + par[2] * t; beta <- exp(par[3]); z <- beta * (y - mu)
  if (fam == "wei") {
    if (tau == 0) return(-mean(log(beta) + z - exp(z)))
    return(beta^tau * gamma(1 + tau) / (1 + tau)^(1 + tau) -
             (1 + 1 / tau) * mean((beta * exp(z - exp(z)))^tau))
  }
  if (tau == 0) return(mean(-log(beta) + z^2 / 2))
  k <- (2 * pi)^(-tau / 2) * beta^tau
  k / sqrt(1 + tau) - (1 + 1 / tau) * k * mean(exp(-tau * z^2 / 2))
}
## Starting values: least squares, the MLE and a robust fit (slope of Theil
## and Sen, median of the residuals and their MAD). The solution with the
## smallest objective function is kept. The robust start matters in Part B,
## because the other two are affected by the contamination.
theil.sen <- function(t, y, ij) {
  dt <- t[ij[2, ]] - t[ij[1, ]]; ok <- dt != 0
  b <- median((y[ij[2, ]] - y[ij[1, ]])[ok] / dt[ok])
  r <- y - b * t
  c(median(r), b, log(1 / max(mad(r), 1e-6)))
}
## ij is the matrix of the pairs of observations, combn(n, 2), computed once.
## It is only needed for the robust start.
fit.reg <- function(t, y, tau, fam, ij = NULL) {
  m <- median(y); y0 <- y - m
  run <- function(s) try(optim(s, obj.reg, t = t, y = y0, tau = tau, fam = fam,
                               method = "BFGS", control = list(maxit = 1000, reltol = 1e-12)),
                         silent = TRUE)
  ls <- lm.fit(cbind(1, t), y0)
  cand <- list(run(c(unname(ls$coefficients), log(1 / sd(ls$residuals)))))
  if (tau > 0) {
    f0 <- fit.reg(t, y, 0, fam)
    if (!any(is.na(f0))) cand <- c(cand, list(run(c(f0[1] - m, f0[2], log(f0[3])))))
  }
  if (!is.null(ij)) cand <- c(cand, list(run(theil.sen(t, y0, ij))))
  ok <- sapply(cand, function(o) !inherits(o, "try-error") && is.finite(o$value))
  if (!any(ok)) return(rep(NA, 3))
  cand <- cand[ok]
  o <- cand[[which.min(sapply(cand, function(o) o$value))]]
  c(o$par[1] + m, o$par[2], exp(o$par[3]))
}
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
crit <- qchisq(0.95, 1)
taus <- c(0, 0.2, 0.5)
gen <- function(nn, fam) if (fam == "wei") log(rexp(nn)) else rnorm(nn)

## ============================================================ Part A
cat("\n===== Part A. Sizes with", M.A, "replications =====\n")
cat("Standard error of an estimated size 0.05:", round(sqrt(0.05 * 0.95 / M.A), 4), "\n")
set.seed(2026)
tabA <- NULL
for (fam in c("wei", "lno")) for (nn in c(50, 100, 200)) {
  tt <- runif(nn); tt <- tt - mean(tt); S <- mean(tt^2)
  for (tau in taus) {
    k <- kappa(tau, fam); s22 <- sigma22(tau, fam)
    r <- replicate(M.A, {
      f <- fit.reg(tt, 0.5 + tt + gen(nn, fam) / 1.5, tau, fam)
      c(nn * f[3]^2 * (f[2] - 1)^2 * S / k > crit,
        nn * (f[3] - 1.5)^2 / (f[3]^2 * s22) > crit)
    })
    tabA <- rbind(tabA, data.frame(family = fam, n = nn, tau = tau,
                                   size.slope = mean(r[1, ], na.rm = TRUE),
                                   size.shape = mean(r[2, ], na.rm = TRUE),
                                   failures = sum(is.na(r[1, ]))))
  }
  cat("done:", fam, nn, "\n")
}
print(tabA, row.names = FALSE)

## ============================================================ Part B
cat("\n===== Part B. Test of the slope with contaminated observations =====\n")
cat("n = 100. Contamination: the observations with the largest values of the\n",
    "explanatory variable, in the proportion eps, are multiplied by 50 (outliers)\n",
    "or divided by 50 (inliers), as in the simulation of a single sample.\n",
    "size:  data with slope 1, test of slope = 1.\n",
    "power: data with slope 1.6, test of slope = 1.\n",
    "mean.g1 and mean.beta are the means of the estimates when the slope is 1\n",
    "(true values 1 and 1.5).\n")
set.seed(2027)
nn <- 100
tt <- runif(nn); tt <- tt - mean(tt); S <- mean(tt^2)
ord <- order(tt, decreasing = TRUE)
IJ <- combn(nn, 2)
scen <- list(c("none", 0), c("outliers", 0.05), c("outliers", 0.10),
             c("inliers", 0.05), c("inliers", 0.10))
tabB <- NULL
for (fam in c("wei", "lno")) for (sc in scen) {
  eps <- as.numeric(sc[2]); idx <- if (eps > 0) ord[seq_len(round(eps * nn))] else integer(0)
  shift <- if (sc[1] == "outliers") log(50) else -log(50)
  for (tau in taus) {
    k <- kappa(tau, fam)
    one <- function(g1) {
      y <- 0.5 + g1 * tt + gen(nn, fam) / 1.5
      y[idx] <- y[idx] + shift
      f <- fit.reg(tt, y, tau, fam, ij = IJ)
      c(nn * f[3]^2 * (f[2] - 1)^2 * S / k > crit, f[2], f[3])
    }
    r0 <- replicate(M.B, one(1)); r1 <- replicate(M.B, one(1.6))
    tabB <- rbind(tabB, data.frame(family = fam, contamination = sc[1], eps = eps, tau = tau,
                                   size = mean(r0[1, ], na.rm = TRUE),
                                   power = mean(r1[1, ], na.rm = TRUE),
                                   mean.g1 = mean(r0[2, ], na.rm = TRUE),
                                   mean.beta = mean(r0[3, ], na.rm = TRUE),
                                   failures = sum(is.na(r0[1, ])) + sum(is.na(r1[1, ]))))
  }
  cat("done:", fam, sc, "\n")
}
tabB[5:8] <- round(tabB[5:8], 3)
print(tabB, row.names = FALSE)
