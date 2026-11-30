## Wald-type tests for the equality of the means of two lognormal
## populations, H0: exp(mu1 + sigma1^2/2) = exp(mu2 + sigma2^2/2), with
## minimum DPD estimators computed
##   (a) in the original scale, as in Basu, Mandal, Martin and Pardo (2018),
##   (b) on the logarithmic scale.
## For both, with E_i = exp(mu_i + sigma_i^2/2) and g_i = E_i (1, sigma_i)',
##   W = (E_1 - E_2)^2 / ( g_1' V_1 g_1 / n_1 + g_2' V_2 g_2 / n_2 ),
## V_i being the asymptotic variance-covariance matrix of the estimator of
## (mu_i, sigma_i). On the logarithmic scale it is explicit,
##   V_i = sigma_i^2 diag( k1(lambda), k2(lambda) / 2 ),
## so that
##   W = (E_1 - E_2)^2 /
##       sum_i E_i^2 sigma_i^2 [ k1(lambda) + sigma_i^2 k2(lambda) / 2 ] / n_i.
## In the original scale V_i depends on sigma_i and it is computed by
## numerical integration on a grid and interpolated.
##   (c) on the logarithmic scale with a common shape parameter, that is,
##       the regression log X_i = gamma_0 + gamma_1 d_i + sigma eps_i with
##       the indicator d_i of the second sample, for which H0 is gamma_1 = 0,
##         W = n_1 n_2 / (n_1 + n_2) * gamma_1^2 / ( sigma^2 k1(lambda) ).
##       It is only valid when sigma_1 = sigma_2.
## Part A checks the asymptotic variance of the slope of the regression,
## kappa_g(lambda) / beta^2 * n^2 / (n_1 n_2), for the Weibull distribution
## (kappa_g = varphi of the Rayleigh paper) and the lognormal one (kappa_g = k1).
## Part B uses the simulation designs of Figures 3 and 4 of the 2018 paper.
## No packages are required. Running time: several minutes.

## --------------------------------------------- constants, log scale
k1 <- function(l) (1 + l^2 / (1 + 2 * l))^(3 / 2)
k2 <- function(l) 2 * ((4 * l^2 + 2) / (1 + 2 * l)^(5 / 2) - l^2 / (1 + l)^3) *
                  (1 + l)^5 / (l^2 + 2)^2
V.log <- function(sigma, lambda)
  diag(c(sigma^2 * k1(lambda), sigma^2 * k2(lambda) / 2))

## ------------------------- asymptotic matrix in the scale c, (mu, sigma)
parts <- function(y, b) {
  z <- b * y
  list(s1 = b * z, s2 = (1 - z^2) / b, f = b * dnorm(z))
}
V.scale <- function(sigma, lambda, c) {
  b <- 1 / sigma; L <- 40 / b
  int <- function(g) integrate(g, -L, L, subdivisions = 2000L,
                               rel.tol = 1e-9, stop.on.error = FALSE)$value
  sc <- function(p, i) if (i == 1) p$s1 else p$s2
  el <- function(i, j, t) int(function(y) {
    p <- parts(y, b); sc(p, i) * sc(p, j) * p$f^(1 + t) * exp(-c * t * y) })
  J  <- matrix(c(el(1, 1, lambda), el(1, 2, lambda),
                 el(1, 2, lambda), el(2, 2, lambda)), 2, 2)
  xi <- sapply(1:2, function(i) int(function(y) {
    p <- parts(y, b); sc(p, i) * p$f^(1 + lambda) * exp(-c * lambda * y) }))
  K  <- matrix(c(el(1, 1, 2 * lambda), el(1, 2, 2 * lambda),
                 el(1, 2, 2 * lambda), el(2, 2, 2 * lambda)), 2, 2) - tcrossprod(xi)
  Ji <- solve(J)
  Tm <- diag(c(1, -sigma^2))                 # from (mu, 1/sigma) to (mu, sigma)
  Tm %*% Ji %*% K %*% Ji %*% Tm
}

## check: on the logarithmic scale the numerical matrix is the closed form
cat("Check, sigma = 0.7, lambda = 0.2, logarithmic scale.\n")
print(round(V.scale(0.7, 0.2, 0), 6)); print(round(V.log(0.7, 0.2), 6))

## interpolation of the matrix of the original scale as a function of sigma
sig.grid <- seq(0.15, 3, length.out = 40)
make.V.orig <- function(lambda) {
  M <- sapply(sig.grid, function(s) { V <- V.scale(s, lambda, 1)
                                      c(V[1, 1], V[1, 2], V[2, 2]) })
  f11 <- splinefun(sig.grid, M[1, ]); f12 <- splinefun(sig.grid, M[2, ])
  f22 <- splinefun(sig.grid, M[3, ])
  function(sigma) matrix(c(f11(sigma), f12(sigma), f12(sigma), f22(sigma)), 2, 2)
}

## ------------------------------------------------------- estimators
## y = log x. Returns (mu, sigma).
objective <- function(par, y, lambda, c) {
  mu <- par[1]; b <- exp(par[2]); kappa <- c * lambda / b
  z <- b * (y - mu)
  b^lambda * exp(-c * lambda * mu) * (2 * pi)^(-lambda / 2) / sqrt(1 + lambda) *
    exp(kappa^2 / (2 * (1 + lambda))) -
    (1 + 1 / lambda) * mean((b * dnorm(z))^lambda * exp(-c * lambda * y))
}
mdpde <- function(y, lambda, c) {
  o <- optim(c(median(y), -log(mad(y))), objective, y = y, lambda = lambda,
             c = c, method = "BFGS")
  c(o$par[1], exp(-o$par[2]))
}
mle <- function(y) c(mean(y), sqrt(mean((y - mean(y))^2)))

## ---------------------------------------------------- test statistic
wald <- function(e1, e2, n1, n2, V1, V2) {
  E1 <- exp(e1[1] + e1[2]^2 / 2); E2 <- exp(e2[1] + e2[2]^2 / 2)
  g1 <- E1 * c(1, e1[2]); g2 <- E2 * c(1, e2[2])
  (E1 - E2)^2 / (sum(g1 * (V1 %*% g1)) / n1 + sum(g2 * (V2 %*% g2)) / n2)
}


## =============================================================== Part A
## Regression with a dichotomous explanatory variable and common shape.
## Objective on the logarithmic scale: the integral of f^(1+lambda) is
## beta^lambda m(lambda), the same for all the observations.
varphi <- function(l) (gamma(2 * l + 1) / (1 + 2 * l)^(2 * l + 2)) /
                      (gamma(l + 1) / (1 + l)^(l + 2))^2
obj.reg <- function(par, y, d, lambda, family) {
  b <- exp(par[3]); z <- b * (y - par[1] - par[2] * d)
  if (family == "weibull") {
    m <- gamma(1 + lambda) / (1 + lambda)^(1 + lambda); g <- exp(z - exp(z))
  } else {
    m <- (2 * pi)^(-lambda / 2) / sqrt(1 + lambda);     g <- dnorm(z)
  }
  b^lambda * m - (1 + 1 / lambda) * mean((b * g)^lambda)
}
## returns (gamma_0, gamma_1, beta)
mdpde.reg <- function(y, d, lambda, family) {
  y0 <- y[d == 0]; y1 <- y[d == 1]
  st <- c(median(y0), median(y1) - median(y0), -log(mad(c(y0 - median(y0), y1 - median(y1)))))
  o <- optim(st, obj.reg, y = y, d = d, lambda = lambda, family = family, method = "BFGS")
  c(o$par[1:2], exp(o$par[3]))
}

set.seed(2026)
n1 <- 120; n2 <- 80; n <- n1 + n2; d <- rep(0:1, c(n1, n2))
beta0 <- 1.5; gamma1 <- 0.3; lambda <- 0.5; R <- 2000
tA <- NULL
for (family in c("weibull", "lognormal")) {
  kap <- if (family == "weibull") varphi(lambda) else k1(lambda)
  est <- replicate(R, {
    e <- if (family == "weibull") log(rexp(n)) else rnorm(n)
    mdpde.reg(e / beta0 + gamma1 * d, d, lambda, family)
  })
  W <- n1 * n2 / n * est[3, ]^2 * (est[2, ] - gamma1)^2 / kap
  tA <- rbind(tA, c(simulated = n * var(est[2, ]) * beta0^2 * n1 * n2 / n^2,
                    kappa = kap, size.W = mean(W > qchisq(0.95, 1))))
}
rownames(tA) <- c("Weibull", "Lognormal")
cat("\nPart A. Variance of the slope, normalized, against kappa_g(0.5), and\n")
cat("proportion of rejections of the Wald-type test of the true value.\n")
print(round(tA, 4))

## =============================================================== Part B
## -------------------------------------------------------- simulation
## n: total sample size, n1 / n2 = 1.5. A proportion eps of the second
## sample is replaced by lognormal observations with parameters (cmu, s2).
lambdas <- c(0.1, 0.2, 0.5)
V.orig  <- lapply(lambdas, make.V.orig)
crit    <- qchisq(0.95, 1)

simulate <- function(n, mu1, mu2, s1, s2, eps, cmu, R = 1000) {
  n1 <- round(0.6 * n); n2 <- n - n1; k <- round(eps * n2)
  dd <- rep(0:1, c(n1, n2))
  res <- replicate(R, {
    y1 <- mu1 + s1 * rnorm(n1); y2 <- mu2 + s2 * rnorm(n2)
    if (k > 0) y2[seq_len(k)] <- cmu + s2 * rnorm(k)
    m1 <- mle(y1); m2 <- mle(y2)
    out <- wald(m1, m2, n1, n2, diag(c(m1[2]^2, m1[2]^2 / 2)),
                diag(c(m2[2]^2, m2[2]^2 / 2))) > crit
    for (i in seq_along(lambdas)) {
      l <- lambdas[i]
      a1 <- mdpde(y1, l, 1); a2 <- mdpde(y2, l, 1)
      b1 <- mdpde(y1, l, 0); b2 <- mdpde(y2, l, 0)
      p  <- mdpde.reg(c(y1, y2), dd, l, "lognormal")     # common shape
      out <- c(out,
        wald(a1, a2, n1, n2, V.orig[[i]](a1[2]), V.orig[[i]](a2[2])) > crit,
        wald(b1, b2, n1, n2, V.log(b1[2], l), V.log(b2[2], l)) > crit,
        n1 * n2 / (n1 + n2) * p[3]^2 * p[2]^2 / k1(l) > crit)
    }
    out
  })
  r <- rowMeans(res)
  names(r) <- c("Wald", paste0(rep(c("orig.", "log.", "pool."), length(lambdas)),
                               rep(lambdas, each = 3)))
  r
}

set.seed(2026)
s <- sqrt(0.4)

cat("\nSetting 1 (Figure 3 of the 2018 paper): mu2 = 0, sigma1^2 = sigma2^2 = 0.4.\n")
cat("Contamination: 5% of the second sample from lognormal(5, 0.4).\n")
t1 <- NULL; lab <- NULL
for (n in c(50, 100)) for (mu1 in c(0, 0.3, 0.8)) for (eps in c(0, 0.05)) {
  t1  <- rbind(t1, simulate(n, mu1, 0, s, s, eps, 5))
  lab <- rbind(lab, c(n = n, mu1 = mu1, eps = eps))
}
print(cbind(lab, round(t1, 3)))

cat("\nSetting 2 (Figure 4 of the 2018 paper): mu1 = mu2 = 0, sigma^2 = 1, level.\n")
cat("Contamination: 5% of the second sample from lognormal(-10, 1).\n")
t2 <- NULL; lab <- NULL
for (n in c(100, 200, 300)) for (eps in c(0, 0.05)) {
  t2  <- rbind(t2, simulate(n, 0, 0, 1, 1, eps, -10))
  lab <- rbind(lab, c(n = n, eps = eps))
}
print(cbind(lab, round(t2, 3)))
