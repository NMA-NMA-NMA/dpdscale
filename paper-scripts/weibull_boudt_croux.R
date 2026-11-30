## Minimum DPD estimators of the Weibull parameters on the logarithmic scale
## (c = 0) and on the original scale (c = 1), compared with the repeated
## median and the median/Qn estimators of Boudt, Caliskan and Croux (2011),
## Metrika 73, 187-209, in the simulation design of their Table 2 and with
## the data of Hoel (1972) of their Section 6.
##
## Parameters: alpha = exp(mu) is the scale parameter and beta the shape
## parameter. tau is the tuning parameter of the DPD.
## No packages are required.

## ------------------------------------------ asymptotic quantities
parts <- function(y, beta) {
  z <- beta * y
  w <- exp(z)
  list(s1 = beta * (w - 1),                        # score of mu
       s2 = 1 / beta + (z / beta) * (1 - w),       # score of beta
       f  = beta * exp(z - w))                     # extreme value density
}
## V = J^{-1} K J^{-1} for (mu, beta) at mu = 0.
## NULL when K does not exist, that is, when (1 + 2 tau) beta <= 2 c tau.
asymp <- function(beta, tau, c) {
  if ((1 + 2 * tau) * beta <= 2 * c * tau) return(NULL)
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
  Ji %*% K %*% Ji
}

## ------------------------------------------------------ Table 1
## Asymptotic efficiencies with respect to the MLE at alpha = beta = 1.
## With alpha = 1 the asymptotic variance of the estimator of alpha is the
## one of the estimator of mu. The values of the repeated median (RM) and
## of the median/Qn (Qn) are the asymptotic variances of Table 1 of Boudt,
## Caliskan and Croux (2011).
V0 <- asymp(1, 0, 0)
cat("\nAsymptotic variances of the MLE at alpha = beta = 1 (0.608 and 1.109",
    "in the reference):\n")
print(round(c(shape = V0[2, 2], scale = V0[1, 1], covariance = V0[1, 2]), 4))
t1 <- NULL
for (tau in c(0.1, 0.2, 0.3, 0.5)) for (c in c(0, 1)) {
  V <- asymp(1, tau, c)
  t1 <- rbind(t1, c(tau = tau, c = c, shape = V0[2, 2] / V[2, 2],
                    scale = V0[1, 1] / V[1, 1]))
}
t1 <- rbind(t1, c(NA, NA, 0.608 / 0.85, 1.109 / 1.41),
                c(NA, NA, 0.608 / 0.74, 1.109 / 1.79))
rownames(t1) <- c(rep("DPD", 8), "RM", "Qn")
cat("\nTable 1. Asymptotic efficiencies with respect to the MLE, beta = 1.\n")
print(round(t1, 3))

## ------------------------------------------------ estimators
## All the functions receive y = log x and return c(alpha, beta).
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
## starting values from the quartiles of the extreme value distribution
start <- function(y) {
  q <- quantile(y, c(0.25, 0.5, 0.75), names = FALSE)
  b <- (log(log(4)) - log(-log(0.75))) / (q[3] - q[1])
  c(q[2] - log(log(2)) / b, log(b))
}
## The observations are divided by their median before the optimization,
## which does not change the estimators (equivariance under the changes
## of the units of measurement, valid in every scale c).
mdpde <- function(y, tau, c) {
  m <- median(y); y <- y - m
  o <- optim(start(y), objective, y = y, tau = tau, c = c, method = "BFGS")
  c(exp(o$par[1] + m), exp(o$par[2]))
}
mle <- function(y) {
  m <- median(y); y <- y - m
  o <- optim(start(y), negloglik, y = y, method = "BFGS")
  c(exp(o$par[1] + m), exp(o$par[2]))
}
## Repeated median, equations (2.5), (2.6) and (2.9) of the reference
rmed <- function(y) {
  n <- length(y); ys <- sort(y)
  z <- log(-log(1 - (1:n) / (n + 1)))
  D <- outer(z, z, "-")                           # z_j - z_i
  S <- outer(ys, ys, "-") / D                     # slopes
  N <- (outer(z, ys) - outer(ys, z)) / D          # intercepts
  diag(S) <- NA; diag(N) <- NA
  b1 <- median(apply(S, 1, median, na.rm = TRUE))
  b0 <- median(apply(N, 1, median, na.rm = TRUE))
  c(exp(b0), 1 / b1)
}
## Median/Qn, equations (2.11) and (2.12) of the reference
medqn <- function(y) {
  n <- length(y); h <- n %/% 2 + 1
  sigma <- 1.9577 * sort(as.vector(dist(y)))[choose(h, 2)]
  c(exp(median(y) - sigma * log(log(2))), 1 / sigma)
}
all.est <- function(y)
  c(mle(y), rmed(y), medqn(y), mdpde(y, 0.2, 1), mdpde(y, 0.2, 0),
    mdpde(y, 0.5, 1), mdpde(y, 0.5, 0))
est.names <- c("ML", "RM", "Qn", "c1.t0.2", "c0.t0.2", "c1.t0.5", "c0.t0.5")

## ------------------------------------------------------ Table 2
## Design of Table 2 of the reference: alpha0 = beta0 = 1, n = 100, and 10
## observations replaced by observations of the contaminating distribution.
## The second scheme of the reference, "Weibull (lambda1 = 0.2)", is
## reproduced when the contaminating distribution has scale parameter
## 1/0.2 = 5 (outliers). The scale parameter 0.2 (observations close to
## zero) is added as a further scheme.
## RMSE of the estimators of alpha and beta, and 1000 times the determinant
## of the matrix of mean squared errors and cross products (theta).
set.seed(2026)
n <- 100; M <- 2000; k <- 10
schemes <- list(
  "No contamination"                 = function() numeric(0),
  "Weibull, alpha1 = 5, beta1 = 1"   = function() 5 * rexp(k),
  "Weibull, alpha1 = 0.2, beta1 = 1" = function() 0.2 * rexp(k),
  "Weibull, alpha1 = 1, beta1 = 0.5" = function() rexp(k)^2,
  "Uniform (0, 20)"                  = function() runif(k, 0, 20),
  "Point mass at 100"                = function() rep(100, k))
cat("\nTable 2. n = 100, 10% of replacement contamination, M =", M, "\n")
for (s in names(schemes)) {
  res <- replicate(M, {
    x <- rexp(n); cont <- schemes[[s]]()
    if (length(cont) > 0) x[seq_len(k)] <- cont
    all.est(log(x))
  })
  err <- res - 1                                   # alpha0 = beta0 = 1
  ia <- seq(1, 13, by = 2); ib <- ia + 1
  out <- rbind(alpha = sqrt(rowMeans(err[ia, ]^2)),
               beta  = sqrt(rowMeans(err[ib, ]^2)),
               theta = sapply(1:7, function(j)
                 1000 * det(tcrossprod(err[c(ia[j], ib[j]), ]) / M)))
  colnames(out) <- est.names
  cat("\n", s, "\n", sep = "")
  print(round(out, 2))
}

## ------------------------------------------------------ Table 3
## Data of Hoel (1972): lifetimes in days of 38 male mice. The tenth
## observation, 337, is a recording error and it should be 557 (He and
## Fung, 1999). It is replaced by several values, as in Figure 4 of the
## reference.
hoel <- c(317, 318, 399, 495, 525, 536, 549, 552, 554, 337, 558, 571, 586,
          594, 596, 605, 612, 621, 628, 631, 636, 643, 647, 648, 649, 661,
          663, 666, 670, 695, 697, 700, 705, 712, 713, 738, 748, 753)
t3a <- t3b <- NULL
for (x10 in c(1, 50, 337, 557, 1000, 2000)) {
  x <- hoel; x[10] <- x10
  e <- all.est(log(x))
  t3a <- rbind(t3a, c(x10 = x10, e[seq(1, 13, by = 2)]))
  t3b <- rbind(t3b, c(x10 = x10, e[seq(2, 14, by = 2)]))
}
colnames(t3a) <- colnames(t3b) <- c("x10", est.names)
cat("\nTable 3. Hoel data, estimates of the scale parameter alpha.\n")
print(round(t3a, 1))
cat("\nTable 3 (cont.). Hoel data, estimates of the shape parameter beta.\n")
print(round(t3b, 2))
