## Minimum DPD estimators for the Weibull distribution with unknown shape
## on different scales of the response: Z = X^c (c = 1 original scale,
## c = 1/2) and Z = log X (c = 0, type I extreme value distribution with
## location mu = log(alpha) and scale 1/beta), alpha being the scale
## parameter and beta the shape parameter of the Weibull distribution.
##
## Parameters: mu = log(alpha) and beta. All the integrals are written in
## terms of y = log x, since
##   f_Z^(1+tau)(z) dz = |c|^(-tau) f_Y^(1+tau)(y) exp(-c tau y) dy,
## and the constant |c|^(-tau) cancels in J^{-1} K J^{-1}.
## No packages are required.

## ----------------------------------------------- scores and density
## y is centred at mu (the asymptotic matrices are computed at mu = 0)
parts <- function(y, beta) {
  z <- beta * y
  w <- exp(z)
  list(s1 = beta * (w - 1),                        # score of mu
       s2 = 1 / beta + (z / beta) * (1 - w),       # score of beta
       f  = beta * exp(z - w))                     # extreme value density
}

## ------------------------------------------ asymptotic quantities
## Returns V = J^{-1} K J^{-1} for (mu, beta), J and xi.
## NULL when K does not exist, that is, when (1 + 2 tau) beta <= 2 c tau.
asymp <- function(beta, tau, c) {
  if ((1 + 2 * tau) * beta <= 2 * c * tau) return(NULL)
  ## the left tail decays as exp(r z), z = beta y; the right one much faster
  r <- min(1 + tau - c * tau / beta, 1 + 2 * tau - 2 * c * tau / beta)
  A <- 60 / r
  int1 <- function(g, a, b) integrate(g, a / beta, b / beta, subdivisions = 2000L,
                                      rel.tol = 1e-10, stop.on.error = FALSE)$value
  int <- function(g) int1(g, -A, -10) + int1(g, -10, 6)
  sc <- function(p, i) if (i == 1) p$s1 else p$s2
  el <- function(i, j, t) int(function(y) {
    p <- parts(y, beta); sc(p, i) * sc(p, j) * p$f^(1 + t) * exp(-c * t * y) })
  J  <- matrix(c(el(1, 1, tau), el(1, 2, tau), el(1, 2, tau), el(2, 2, tau)), 2, 2)
  xi <- sapply(1:2, function(i) int(function(y) {
    p <- parts(y, beta); sc(p, i) * p$f^(1 + tau) * exp(-c * tau * y) }))
  K  <- matrix(c(el(1, 1, 2 * tau), el(1, 2, 2 * tau),
                 el(1, 2, 2 * tau), el(2, 2, 2 * tau)), 2, 2) - tcrossprod(xi)
  Ji <- solve(J)
  list(V = Ji %*% K %*% Ji, J = J, xi = xi)
}

## ------------------------------------------------------ Table 1
## Asymptotic variances relative to the MLE, and asymptotic correlation
## between the estimators of mu and beta.
cat("\nCheck of the Fisher information, beta = 1.5.\n")
V0 <- asymp(1.5, 0, 0)$V
eg <- -digamma(1)                                  # Euler constant
cat("Var(mu):  ", V0[1, 1], " theory [1 + 6 (1 - gamma)^2 / pi^2] / beta^2 =",
    (1 + 6 * (1 - eg)^2 / pi^2) / 1.5^2, "\n")
cat("Var(beta):", V0[2, 2], " theory 6 beta^2 / pi^2 =", 6 * 1.5^2 / pi^2, "\n")
cat("Cov:      ", V0[1, 2], " theory 6 (1 - gamma) / pi^2 =", 6 * (1 - eg) / pi^2, "\n")

tab <- NULL
for (beta in c(0.8, 1.5, 2.5, 5)) for (tau in c(0.3, 0.5, 1)) {
  V0 <- asymp(beta, 0, 0)$V
  row <- c(beta = beta, tau = tau)
  for (c in c(1, 0.5, 0)) {
    A <- asymp(beta, tau, c)
    v <- if (is.null(A)) rep(NA, 3) else
      c(A$V[1, 1] / V0[1, 1], A$V[2, 2] / V0[2, 2],
        A$V[1, 2] / sqrt(A$V[1, 1] * A$V[2, 2]))
    names(v) <- paste0(c("mu", "beta", "corr"), ".c", c)
    row <- c(row, v)
  }
  tab <- rbind(tab, row)
}
cat("\nTable 1. Ratio of asymptotic variances to the MLE (mu, beta) and correlation.\n")
rownames(tab) <- NULL
print(round(tab, 4))

## ------------------------------------------------------ Table 2
## Influence function at points x close to zero, and at a large one, beta < 1.
## IF(x) = J^{-1} [ s(y) f^tau(y) exp(-c tau y) - xi ],  y = log x.
infl <- function(x, beta, tau, c) {
  A <- asymp(beta, tau, c); y <- log(x); p <- parts(y, beta)
  as.vector(solve(A$J) %*% (c(p$s1, p$s2) * p$f^tau * exp(-c * tau * y) - A$xi))
}
cat("\nTable 2. Influence function (mu, beta), beta = 0.8, tau = 0.5.\n")
t2 <- NULL
for (x in 10^c(-2, -4, -6, -8, 2))
  t2 <- rbind(t2, c(x = x, c1 = infl(x, 0.8, 0.5, 1), c0 = infl(x, 0.8, 0.5, 0)))
colnames(t2) <- c("x", "mu.c1", "beta.c1", "mu.c0", "beta.c0")
print(signif(t2, 4))

## ------------------------------------------------ estimators
## Objective function on the scale c, with y = log x:
##   beta^tau exp(-c tau mu) Gamma(a) / (1 + tau)^a,  a = 1 + tau - c tau/beta,
##   - (1 + 1/tau) mean[ f_Y^tau(y_i) exp(-c tau y_i) ].
objective <- function(par, y, tau, c) {
  mu <- par[1]; beta <- exp(par[2])
  a <- 1 + tau - c * tau / beta
  if (a <= 0) return(1e10)
  z <- beta * (y - mu)
  beta^tau * exp(-c * tau * mu) * gamma(a) / (1 + tau)^a -
    (1 + 1 / tau) * mean((beta * exp(z - exp(z)))^tau * exp(-c * tau * y))
}
negloglik <- function(par, y) {
  mu <- par[1]; beta <- exp(par[2]); z <- beta * (y - mu)
  -mean(log(beta) + z - exp(z))
}
## robust starting values from the quartiles of the extreme value distribution
start <- function(y) {
  q <- quantile(y, c(0.25, 0.5, 0.75), names = FALSE)
  b <- (log(log(4)) - log(-log(0.75))) / (q[3] - q[1])
  c(q[2] - log(log(2)) / b, log(b))
}
mdpde <- function(y, tau, c) {
  o <- optim(start(y), objective, y = y, tau = tau, c = c, method = "BFGS")
  c(o$par[1], exp(o$par[2]))
}
mle <- function(y) {
  o <- optim(start(y), negloglik, y = y, method = "BFGS")
  c(o$par[1], exp(o$par[2]))
}

## ------------------------------------------------------ Table 3
## Simulation check of the asymptotic variances, without contamination.
set.seed(2026)
n <- 200; R <- 2000; beta0 <- 1.5; tau <- 0.5
ys <- replicate(R, log(rexp(n)) / beta0)        # mu = 0, that is, alpha = 1
E1 <- apply(ys, 2, mdpde, tau = tau, c = 1)
E0 <- apply(ys, 2, mdpde, tau = tau, c = 0)
t3 <- rbind(
  "c=1, n*var"     = n * apply(E1, 1, var),
  "c=1, asymptotic" = diag(asymp(beta0, tau, 1)$V),
  "c=0, n*var"     = n * apply(E0, 1, var),
  "c=0, asymptotic" = diag(asymp(beta0, tau, 0)$V))
colnames(t3) <- c("mu", "beta")
cat("\nTable 3. Simulation check, n = 200, beta = 1.5, tau = 0.5.\n")
print(round(t3, 3))

## ------------------------------------------------------ Table 4
## Contamination: a proportion eps of the observations is multiplied by
## 50 (outliers) or divided by 50 (inliers). Bias and RMSE.
sim.cont <- function(eps, factor, R = 2000, n = 200, beta0 = 1.5, tau = 0.5) {
  res <- replicate(R, {
    y <- log(rexp(n)) / beta0
    k <- rbinom(1, n, eps)
    if (k > 0) y[seq_len(k)] <- y[seq_len(k)] + log(factor)
    c(mle(y), mdpde(y, tau, 1), mdpde(y, tau, 0))
  })
  truth <- rep(c(0, beta0), 3)
  out <- rbind(bias = rowMeans(res) - truth,
               rmse = sqrt(rowMeans((res - truth)^2)))
  colnames(out) <- c("mu.MLE", "beta.MLE", "mu.c1", "beta.c1", "mu.c0", "beta.c0")
  out
}
cat("\nTable 4. Bias and RMSE, n = 200, beta = 1.5, tau = 0.5.\n")
for (sc in list(c(0, 1), c(0.05, 50), c(0.10, 50), c(0.05, 1 / 50), c(0.10, 1 / 50))) {
  cat("\neps =", sc[1], " factor =", sc[2], "\n")
  print(round(sim.cont(sc[1], sc[2]), 3))
}
