## One-step and iterated scoring estimators for the minimum DPD estimator of
## the log-location-scale regression model on the logarithmic scale (c = 0).
##
## Model: log X_i = x_i' gamma + eps_i / beta, eps_i with density g.
## Here g is the type I extreme value density (Weibull distribution).
## lambda is the tuning parameter of the DPD.
##
## With centred explanatory variables, v_i = x_i - mean(x), and
## theta* = (delta, gamma0*, beta), the scoring step is explicit because on the
## logarithmic scale the matrices of each observation do not depend on gamma:
##
##   delta_new         = delta + (V'V)^{-1} V' (psi(z) g(z)^lambda) / (beta A11)
##   (gamma0*, beta)_new = (gamma0*, beta) + D^{-1}(beta) A^{-1} (mean(r(z) g(z)^lambda) - a)
##
## with z_i = beta (y_i - gamma0* - v_i' delta), r(z) = (psi(z), 1 - z psi(z)),
## D^{-1}(beta) = diag(1/beta, beta), and A = A_lambda, a = a_lambda the
## constants of the article, which depend only on g and lambda.
##
## Part A compares, with the insulating fluid data of Nelson (1990), the robust
## initial estimator, the estimators after one, two and three steps, the
## iterated scoring and the full optimization of the objective function.
## Part B is a small simulation with contaminated samples.
##
## No external file is read and no package is required.

## ------------------------------------------------------------ density g
g.ev   <- function(z) exp(z - exp(z))              # type I extreme value density
psi.ev <- function(z) exp(z) - 1                   # psi = -g'/g

## Constants A_lambda (2 x 2) and a_lambda (2) by numerical integration
constants <- function(lambda) {
  r <- function(z, i) if (i == 1) psi.ev(z) else 1 - z * psi.ev(z)
  int <- function(f) integrate(f, -60, -10, rel.tol = 1e-12, subdivisions = 2000L)$value +
    integrate(f, -10, 6, rel.tol = 1e-12, subdivisions = 2000L)$value
  el <- function(i, j, t) int(function(z) r(z, i) * r(z, j) * g.ev(z)^(1 + t))
  A  <- function(t) matrix(c(el(1, 1, t), el(1, 2, t), el(1, 2, t), el(2, 2, t)), 2, 2)
  a  <- sapply(1:2, function(i) int(function(z) r(z, i) * g.ev(z)^(1 + lambda)))
  A1 <- A(lambda); A2 <- A(2 * lambda)
  Sigma <- solve(A1) %*% (A2 - tcrossprod(a)) %*% solve(A1)
  list(A = A1, a = a, Sigma = Sigma, kappa = A2[1, 1] / A1[1, 1]^2)
}

## ------------------------------------------------------- scoring step
## th = c(delta (k values), gamma0*, beta); V is the centred design matrix (n x k)
step <- function(th, V, y, lambda, cst) {
  k <- ncol(V); delta <- th[1:k]; g0 <- th[k + 1]; beta <- th[k + 2]
  z <- beta * (y - g0 - as.vector(V %*% delta))
  q <- g.ev(z)^lambda
  r1 <- psi.ev(z); r2 <- 1 - z * psi.ev(z)
  d.delta <- solve(crossprod(V), crossprod(V, r1 * q)) / (beta * cst$A[1, 1])
  u <- c(mean(r1 * q) - cst$a[1], mean(r2 * q) - cst$a[2])
  d.loc <- c(1 / beta, beta) * solve(cst$A, u)
  ## the step is halved if the new value of beta is not positive
  h <- 1
  while (beta + h * d.loc[2] <= 0) h <- h / 2
  th + h * c(as.vector(d.delta), d.loc)
}
iterate <- function(th, V, y, lambda, cst, tol = 1e-12, maxit = 500) {
  for (m in seq_len(maxit)) {
    new <- step(th, V, y, lambda, cst)
    if (max(abs(new - th)) < tol) return(list(par = new, iter = m, conv = TRUE))
    th <- new
  }
  list(par = th, iter = maxit, conv = FALSE)
}

## ---------------------------------------------- robust initial estimator
## Slope: Theil-Sen estimator (median of the slopes of all the pairs of
## observations with different values of the explanatory variable).
## Intercept and shape: the estimators of Olive (2006) used by Boudt et al.
## (2011), applied to the residuals, sigma = 1.3037 MAD and
## mu = median - sigma log(log 2). Only one explanatory variable is considered.
initial <- function(V, y) {
  v <- V[, 1]; n <- length(y)
  ij <- which(upper.tri(matrix(0, n, n)), arr.ind = TRUE)
  dv <- v[ij[, 2]] - v[ij[, 1]]
  delta <- median(((y[ij[, 2]] - y[ij[, 1]]) / dv)[dv != 0])
  res <- y - v * delta
  sigma <- 1.3037 * mad(res, constant = 1)
  c(delta, median(res) - sigma * log(log(2)), 1 / sigma)
}

## --------------------------------- objective function and its minimization
objective <- function(par, V, y, lambda) {
  k <- ncol(V); beta <- exp(par[k + 2])
  z <- beta * (y - par[k + 1] - as.vector(V %*% par[1:k]))
  mean(beta^lambda * gamma(1 + lambda) / (1 + lambda)^(1 + lambda) -
         (1 + 1 / lambda) * (beta * g.ev(z))^lambda)
}
full <- function(start, V, y, lambda) {
  k <- ncol(V)
  op <- function(s, method, maxit) optim(s, objective, V = V, y = y, lambda = lambda,
                                         method = method,
                                         control = list(maxit = maxit, reltol = 1e-15))
  s <- c(start[1:(k + 1)], log(start[k + 2]))
  o <- op(op(op(s, "BFGS", 1000)$par, "Nelder-Mead", 20000)$par, "BFGS", 2000)
  list(par = c(o$par[1:(k + 1)], exp(o$par[k + 2])), value = o$value)
}
obj.at <- function(th, V, y, lambda) {
  k <- ncol(V); objective(c(th[1:(k + 1)], log(th[k + 2])), V, y, lambda)
}

## =================================================================== Part A
## Times to breakdown in minutes at seven voltages (kV); 76 observations
## (Nelson, 1990, Accelerated Testing, Wiley, Table 3.1).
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
y <- log(time); v <- log(voltage); n <- length(y)
V <- matrix(v - mean(v), ncol = 1)

cat("\n================ Part A: insulating fluid data, n =", n, "\n")
for (lambda in c(0.2, 0.5)) {
  cst <- constants(lambda)
  th0 <- initial(V, y)
  th1 <- step(th0, V, y, lambda, cst)
  th2 <- step(th1, V, y, lambda, cst)
  th3 <- step(th2, V, y, lambda, cst)
  it  <- iterate(th0, V, y, lambda, cst)
  t.it <- system.time(iterate(th0, V, y, lambda, cst))["elapsed"]
  t.op <- system.time(fu <- full(th0, V, y, lambda))["elapsed"]
  tab <- rbind("Initial (Theil-Sen, Olive)" = th0, "One step" = th1, "Two steps" = th2,
               "Three steps" = th3, "Iterated scoring" = it$par,
               "Full optimization" = fu$par)
  out <- data.frame(gamma1 = tab[, 1], gamma0c = tab[, 2], beta = tab[, 3],
                    objective = apply(tab, 1, obj.at, V = V, y = y, lambda = lambda))
  cat("\nlambda =", lambda, "\n")
  cat("a_lambda =", format(cst$a, digits = 6), "  kappa_g =", format(cst$kappa, digits = 6),
      "  Sigma22 =", format(cst$Sigma[2, 2], digits = 6), "\n")
  print(format(out, digits = 8))
  cat("Iterations of the scoring until convergence:", it$iter, " converged:", it$conv, "\n")
  cat("Largest absolute difference between the iterated scoring and the full optimization:",
      format(max(abs(it$par - fu$par)), digits = 3), "\n")
  cat("Elapsed seconds, iterated scoring:", format(t.it, digits = 3),
      "  full optimization:", format(t.op, digits = 3), "\n")
  ## standard errors of the article, for the iterated scoring and for one step
  se <- function(th) c(se.gamma1 = sqrt(cst$kappa / (th[3]^2 * sum(V^2))),
                       se.beta = th[3] * sqrt(cst$Sigma[2, 2] / n))
  cat("Standard errors (gamma1, beta), iterated scoring:", format(se(it$par), digits = 5),
      "  one step:", format(se(th1), digits = 5), "\n")
  cat("Intercept of the model with log voltage not centred, iterated scoring:",
      format(it$par[2] - mean(v) * it$par[1], digits = 7), "\n")
}

## =================================================================== Part B
## Simulation. n = 100, one explanatory variable equally spaced in [-1, 1],
## gamma0 = 0.5, gamma1 = 1, beta = 1.5. A proportion eps of the observations
## is contaminated: "small" subtracts 6 from log X (observations close to
## zero) and "large" adds 6. RMSE of the estimators of gamma1 and beta.
RUN.SIM <- TRUE
if (RUN.SIM) {
  set.seed(20261127)
  R <- 1000; n <- 100; lambda <- 0.5
  cst <- constants(lambda)
  x <- seq(-1, 1, length.out = n); V <- matrix(x - mean(x), ncol = 1)
  g0 <- 0.5; g1 <- 1; beta <- 1.5
  sim <- function(eps, type) {
    est <- array(NA, c(R, 4, 2), dimnames = list(NULL,
      c("Initial", "One step", "Two steps", "Iterated"), c("gamma1", "beta")))
    noconv <- 0
    for (r in seq_len(R)) {
      y <- g0 + g1 * x + log(rexp(n)) / beta        # log of a Weibull variable
      m <- round(eps * n)
      if (m > 0) {
        id <- sample(n, m)
        y[id] <- y[id] + if (type == "small") -6 else 6
      }
      th0 <- initial(V, y)
      th1 <- step(th0, V, y, lambda, cst)
      th2 <- step(th1, V, y, lambda, cst)
      it  <- iterate(th0, V, y, lambda, cst, tol = 1e-9, maxit = 300)
      if (!it$conv) noconv <- noconv + 1
      est[r, , ] <- rbind(th0[c(1, 3)], th1[c(1, 3)], th2[c(1, 3)], it$par[c(1, 3)])
    }
    rmse <- cbind(gamma1 = sqrt(colMeans((est[, , 1] - g1)^2)),
                  beta = sqrt(colMeans((est[, , 2] - beta)^2)))
    list(rmse = rmse, noconv = noconv)
  }
  cat("\n================ Part B: simulation, n =", n, " lambda =", lambda, " R =", R, "\n")
  cat("Asymptotic values of the RMSE without contamination, gamma1:",
      format(sqrt(cst$kappa / (beta^2 * sum(V^2))), digits = 4),
      "  beta:", format(beta * sqrt(cst$Sigma[2, 2] / n), digits = 4), "\n")
  for (sc in list(list(0, "small"), list(0.1, "small"), list(0.1, "large"))) {
    s <- sim(sc[[1]], sc[[2]])
    cat("\nContamination:", sc[[1]], if (sc[[1]] > 0) paste0("(", sc[[2]], ")") else "",
        "  samples without convergence of the iterated scoring:", s$noconv, "\n")
    print(round(s$rmse, 4))
  }
}
