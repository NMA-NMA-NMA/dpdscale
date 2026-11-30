## Minimum DPD estimators for the log-logistic distribution on different
## scales of the response: Z = X^c (c = 1 original scale, c = 1/2) and
## Z = log X (c = 0, logistic distribution with location mu = log(alpha)
## and scale 1/beta).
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
  F <- plogis(z)
  list(s1 = beta * (2 * F - 1),                    # score of mu
       s2 = 1 / beta - (z / beta) * (2 * F - 1),   # score of beta
       f  = beta * F * (1 - F))                    # logistic density
}

## ------------------------------------------ asymptotic quantities
## Returns V = J^{-1} K J^{-1} for (mu, beta), J and xi.
## NULL when K does not exist, that is, when (1 + 2 tau) beta <= 2 c tau.
asymp <- function(beta, tau, c) {
  if ((1 + 2 * tau) * beta <= 2 * c * tau) return(NULL)
  L <- 50 / beta
  int <- function(g) integrate(g, -L, L, subdivisions = 2000L,
                               rel.tol = 1e-10, stop.on.error = FALSE)$value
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
cat("Var(mu): ", V0[1, 1], " theory 3/beta^2 =", 3 / 1.5^2, "\n")
cat("Var(beta):", V0[2, 2], " theory 9 beta^2/(3 + pi^2) =", 9 * 1.5^2 / (3 + pi^2), "\n")

tab <- NULL
for (beta in c(1.5, 2.5, 5, 10)) for (tau in c(0.3, 0.5, 1)) {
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
## Influence function at points x close to zero, beta < 1.
## IF(x) = J^{-1} [ s(y) f^tau(y) exp(-c tau y) - xi ],  y = log x.
infl <- function(x, beta, tau, c) {
  A <- asymp(beta, tau, c); y <- log(x); p <- parts(y, beta)
  as.vector(solve(A$J) %*% (c(p$s1, p$s2) * p$f^tau * exp(-c * tau * y) - A$xi))
}
cat("\nTable 2. Influence function (mu, beta) near zero, beta = 0.8, tau = 0.5.\n")
t2 <- NULL
for (x in 10^c(-2, -4, -6, -8))
  t2 <- rbind(t2, c(x = x, c1 = infl(x, 0.8, 0.5, 1), c0 = infl(x, 0.8, 0.5, 0)))
colnames(t2) <- c("x", "mu.c1", "beta.c1", "mu.c0", "beta.c0")
print(signif(t2, 4))

## ------------------------------------------------ estimators
## Objective function on the scale c, with y = log x:
##   beta^tau exp(-c tau mu) B(1 + tau - c tau/beta, 1 + tau + c tau/beta)
##   - (1 + 1/tau) mean[ f_Y^tau(y_i) exp(-c tau y_i) ].
objective <- function(par, y, tau, c) {
  mu <- par[1]; beta <- exp(par[2])
  if ((1 + tau) * beta <= c * tau) return(1e10)
  F <- plogis(beta * (y - mu))
  beta^tau * exp(-c * tau * mu) *
    beta(1 + tau - c * tau / beta, 1 + tau + c * tau / beta) -
    (1 + 1 / tau) * mean((beta * F * (1 - F))^tau * exp(-c * tau * y))
}
negloglik <- function(par, y) {
  mu <- par[1]; beta <- exp(par[2]); z <- beta * (y - mu)
  -mean(log(beta) + z - 2 * log1p(exp(z)))
}
start <- function(y) c(median(y), log(pi / (mad(y) * sqrt(3))))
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
ys <- replicate(R, rlogis(n) / beta0)           # mu = 0, that is, alpha = 1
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
    y <- rlogis(n) / beta0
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
