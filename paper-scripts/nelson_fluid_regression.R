## Weibull regression (inverse power law) for the times to breakdown of an
## insulating fluid of Nelson, with the minimum DPD estimators on the
## logarithmic scale (c = 0) and on the original scale (c = 1).
##
## Model: log X_i = x_i' gamma + eps_i / beta, eps_i with the type I extreme
## value density g(z) = exp(z - exp(z)); beta is the shape parameter.
## tau is the tuning parameter of the DPD; tau = 0 is the MLE.
## No packages are required (Sleuth3 is only used, if it is installed, to
## check the data).

## ------------------------------------------------------------ data
## Times to breakdown in minutes at seven voltages (kV); 76 observations,
## none of them censored (Nelson, 1990, Accelerated Testing, Wiley).
fluid <- list(
  "26" = c(5.79, 1579.52, 2323.7),
  "28" = c(68.85, 426.07, 110.29, 108.29, 1067.6),
  "30" = c(17.05, 22.66, 21.02, 175.88, 139.07, 144.12, 20.46, 43.40,
           194.90, 47.30, 7.74),
  "32" = c(0.40, 82.85, 9.88, 89.29, 215.10, 2.75, 0.79, 15.93, 3.91, 0.27,
           0.69, 100.58, 27.80, 13.95, 53.24),
  "34" = c(0.96, 4.15, 0.19, 0.78, 8.01, 31.75, 7.35, 6.50, 8.27, 33.91,
           32.52, 3.16, 4.85, 2.78, 4.67, 1.31, 12.06, 36.71, 72.89),
  "36" = c(1.97, 0.59, 2.58, 1.69, 2.71, 25.50, 0.35, 0.99, 3.99, 3.67,
           2.07, 0.96, 5.35, 2.90, 13.77),
  "38" = c(0.47, 0.73, 1.40, 0.74, 0.39, 1.13, 0.09, 2.38))
time    <- unlist(fluid, use.names = FALSE)
voltage <- rep(as.numeric(names(fluid)), lengths(fluid))
n <- length(time)
cat("Number of observations:", n, " per voltage:", lengths(fluid), "\n")
## Check of the data with the package Sleuth3 (case0802), if it is installed
if (requireNamespace("Sleuth3", quietly = TRUE)) {
  d <- Sleuth3::case0802
  same <- isTRUE(all.equal(sort(time + 1000 * voltage),
                           sort(d$Time + 1000 * d$Voltage)))
  cat("Data equal to Sleuth3::case0802:", same, "\n")
  if (!same) for (k in names(fluid)) {
    a <- sort(fluid[[k]]); b <- sort(d$Time[d$Voltage == as.numeric(k)])
    if (length(a) != length(b) || any(abs(a - b) > 1e-8)) {
      cat("Voltage", k, "\n  script: ", a, "\n  Sleuth3:", b, "\n")
    }
  }
} else cat("Sleuth3 is not installed: the data have not been checked.\n")

y  <- log(time)
v  <- log(voltage)
vc <- v - mean(v)                                  # centred log voltage
X.line <- cbind(1, vc)                             # inverse power law
X.one  <- model.matrix(~ factor(voltage) - 1)      # one-way layout

## ------------------------------------------ asymptotic quantities
## Matrices for (mu, beta) of a single observation with mu = 0, scale c.
parts <- function(y, beta) {
  z <- beta * y
  w <- exp(z)
  list(s1 = beta * (w - 1),                        # score of mu
       s2 = 1 / beta + (z / beta) * (1 - w),       # score of beta
       f  = beta * exp(z - w))                     # extreme value density
}
base <- function(beta, tau, c) {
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
  xi <- if (tau == 0) c(0, 0) else sapply(1:2, function(i) int(function(y) {
    p <- parts(y, beta); sc(p, i) * p$f^(1 + tau) * exp(-c * tau * y) }))
  K  <- matrix(c(el(1, 1, 2 * tau), el(1, 2, 2 * tau),
                 el(1, 2, 2 * tau), el(2, 2, 2 * tau)), 2, 2) - tcrossprod(xi)
  list(J = J, K = K)
}
## Estimated variance-covariance matrix of (gamma, beta). For the i-th
## observation the matrices are B_i J B_i' exp(-c tau mu_i) and
## B_i K B_i' exp(-2 c tau mu_i), with mu_i = x_i' gamma and
## B_i = diag(x_i, 1) of dimension (p + 1) x 2.
vcov.dpd <- function(X, par, tau, c) {
  p <- ncol(X); gam <- par[1:p]; beta <- par[p + 1]
  b0 <- base(beta, tau, c)
  if (is.null(b0)) return(matrix(NA, p + 1, p + 1))
  mu <- as.vector(X %*% gam)
  J <- K <- matrix(0, p + 1, p + 1)
  for (i in seq_len(nrow(X))) {
    B <- rbind(cbind(X[i, ], 0), c(0, 1))
    J <- J + exp(-c * tau * mu[i]) * B %*% b0$J %*% t(B)
    K <- K + exp(-2 * c * tau * mu[i]) * B %*% b0$K %*% t(B)
  }
  Ji <- solve(J)
  unname(Ji %*% K %*% Ji)                          # the factors 1/n cancel
}
## Closed form of kappa_g(tau) = varphi(tau) for the extreme value density
kappa <- function(tau) {
  A <- function(t) gamma(t + 3) / (1 + t)^(t + 3) - 2 * gamma(t + 2) / (1 + t)^(t + 2) +
    gamma(t + 1) / (1 + t)^(t + 1)
  A(2 * tau) / A(tau)^2
}

## ------------------------------------------------ estimators
objective <- function(par, X, y, tau, c) {
  p <- ncol(X); mu <- as.vector(X %*% par[1:p]); beta <- exp(par[p + 1])
  z <- beta * (y - mu)
  if (tau == 0) return(-mean(log(beta) + z - exp(z)))
  a <- 1 + tau - c * tau / beta
  if (a <= 0) return(1e10)
  mean(beta^tau * exp(-c * tau * mu) * gamma(a) / (1 + tau)^a -
         (1 + 1 / tau) * (beta * exp(z - exp(z)))^tau * exp(-c * tau * y))
}
## The MLE starts from least squares, and the minimum DPD estimators from
## the MLE and from a least absolute deviations type fit (medians by
## group projected on X); the solution with the smallest objective is kept.
fit <- function(X, y, tau, c = 0) {
  p <- ncol(X)
  ## The objective function is very flat in the regression coefficients,
  ## above all in the original scale, and BFGS alone stops before the
  ## minimum (differences in the second decimal of gamma1 were found on
  ## 26 November 2026). Each run is therefore refined with Nelder-Mead and
  ## a second BFGS, both with a much smaller tolerance.
  run <- function(s) {
    op <- function(s, method, maxit) optim(s, objective, X = X, y = y, tau = tau, c = c,
                                           method = method,
                                           control = list(maxit = maxit, reltol = 1e-15))
    op(op(op(s, "BFGS", 1000)$par, "Nelder-Mead", 20000)$par, "BFGS", 2000)
  }
  if (tau == 0) {
    ## the mean of the extreme value distribution is mu - 0.5772 / beta
    b0 <- pi / (sqrt(6) * sd(lm.fit(X, y)$residuals))
    o <- run(c(lm.fit(X, y + 0.5772 / b0)$coefficients, log(b0)))
  } else {
    o1 <- run(fit(X, y, 0)$raw)
    med <- ave(y, apply(X, 1, paste, collapse = " "), FUN = median)
    rb <- lm.fit(X, med)$coefficients
    o2 <- run(c(rb, log(1.2 / mad(y - as.vector(X %*% rb)))))
    o <- if (o1$value <= o2$value) o1 else o2
  }
  o$par <- unname(o$par)
  list(par = c(o$par[1:p], exp(o$par[p + 1])), raw = o$par, value = o$value)
}

## ------------------------------------------------------ Table 1
## Estimates, standard errors and Wald-type tests in the inverse power law
## model. gamma1 is the exponent of the voltage; t20 is the estimated
## median time to breakdown, in minutes, at the voltage 20 kV.
settings <- list(c(0, 0), c(0.2, 1), c(0.2, 0), c(0.5, 1), c(0.5, 0))
lab <- c("ML", "c1.t0.2", "c0.t0.2", "c1.t0.5", "c0.t0.5")
summary.fit <- function(y) {
  out <- NULL
  for (s in settings) {
    f <- fit(X.line, y, s[1], s[2]); V <- vcov.dpd(X.line, f$par, s[1], s[2])
    se <- unname(sqrt(diag(V)))
    g0 <- f$par[1]; g1 <- f$par[2]; b <- f$par[3]
    t20 <- exp(g0 + g1 * (log(20) - mean(v))) * log(2)^(1 / b)
    out <- rbind(out, c(gamma1 = g1, se.gamma1 = se[2], beta = b, se.beta = se[3],
                        W.gamma1 = (g1 / se[2])^2, W.beta1 = ((b - 1) / se[3])^2,
                        t20 = t20))
  }
  rownames(out) <- lab
  out
}
t1 <- summary.fit(y)
cat("\nTable 1. Inverse power law model. W.gamma1 tests gamma1 = 0 and",
    "W.beta1 tests beta = 1 (chi-square with 1 d.f., 5% critical value 3.84).\n")
print(round(t1, 3))

## Check of the regression proposition on the logarithmic scale:
## Var(gamma1) = kappa(tau) / (beta^2 sum (v_i - mean v)^2).
cat("\nCheck, c = 0: standard error of gamma1 from the general matrix and",
    "from kappa(tau).\n")
for (tau in c(0.2, 0.5)) {
  b <- t1[paste0("c0.t", tau), "beta"]
  cat("tau =", tau, " general:", round(t1[paste0("c0.t", tau), "se.gamma1"], 4),
      " kappa:", round(sqrt(kappa(tau) / (b^2 * sum(vc^2))), 4),
      " kappa(tau) =", round(kappa(tau), 4), "\n")
}

## ------------------------------------------------------ Table 2
## Wald-type test of the inverse power law against the one-way layout with
## seven locations and a common shape parameter (chi-square with 5 d.f.,
## 5% critical value 11.07), and estimates of beta in the one-way layout.
lev <- log(as.numeric(names(fluid)))
Q <- qr.Q(qr(cbind(1, lev)), complete = TRUE)[, 3:7]   # orthogonal complement
t2 <- NULL
for (s in settings) {
  f <- fit(X.one, y, s[1], s[2]); V <- vcov.dpd(X.one, f$par, s[1], s[2])
  L <- t(Q); g <- f$par[1:7]
  W <- as.numeric(t(L %*% g) %*% solve(L %*% V[1:7, 1:7] %*% t(L)) %*% (L %*% g))
  t2 <- rbind(t2, c(beta = f$par[8], W.linear = W, p.value = 1 - pchisq(W, 5)))
}
rownames(t2) <- lab
cat("\nTable 2. One-way layout and test of the inverse power law.\n")
print(round(t2, 3))

## ------------------------------------------------------ Table 3
## Sensitivity: the smallest observation at 26 kV, 5.79, is replaced by
## other values. Estimates of gamma1, beta and median time at 20 kV.
t3 <- NULL
for (x1 in c(0.01, 0.1, 1, 5.79, 100, 1000)) {
  yy <- y; yy[1] <- log(x1)
  s <- summary.fit(yy)
  t3 <- rbind(t3, c(x1 = x1, gamma1 = s[, "gamma1"]),
                  c(x1 = x1, beta = s[, "beta"]),
                  c(x1 = x1, t20 = s[, "t20"]))
}
colnames(t3) <- c("x1", lab)
rownames(t3) <- rep(c("gamma1", "beta", "t20"), 6)
cat("\nTable 3. Sensitivity to the first observation at 26 kV.\n")
print(signif(t3, 4))

## ------------------------------------------------------ Table 4
## Observations with the smallest weights on the logarithmic scale,
## w_i proportional to g^tau(z_i), tau = 0.5, relative to the largest one.
f <- fit(X.line, y, 0.5, 0)
z <- f$par[3] * (y - as.vector(X.line %*% f$par[1:2]))
w <- exp(0.5 * (z - exp(z))); w <- w / max(w)
o <- order(w)[1:8]
cat("\nTable 4. Observations with the smallest weights, c = 0, tau = 0.5.\n")
print(data.frame(voltage = voltage[o], time = time[o], z = round(z[o], 2),
                 weight = round(w[o], 3)))
