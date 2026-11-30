## Checks of the iterated scoring for the minimum DPD estimator on the
## logarithmic scale (c = 0), for the three densities of the article and
## for the two examples in which it had not been tried.
##
## Model: log X_i = g0 + g1 v_i + eps_i / beta, eps_i with density g.
## fam = "wei" (type I extreme value density, Weibull distribution),
##       "lno" (normal density, lognormal distribution),
##       "llo" (logistic density, log-logistic distribution).
## lambda is the tuning parameter of the DPD.
##
## Part A: stress fatigue data of Green (1984), three densities, scoring
##         against the full optimization of the objective function.
## Part B: simulated contaminated samples, lognormal and log-logistic.
## Part C: monthly rainfall of India, trend model, scoring against the
##         estimates already saved by rainfall_trend_selection_v2.R.
##
## No packages are required. Part C reads two files from the data folder,
## whose full path is written in the script for the two computers used.

## --------------------------------------------------------- densities
fams <- list(
  ## z is truncated at 50 inside the exponentials to avoid Inf * 0
  wei = list(g = function(z) exp(z - exp(pmin(z, 50))), psi = function(z) exp(pmin(z, 50)) - 1,
             cuts = c(-60, -10, 6), med = log(log(2)), mad = 1 / 1.3037),
  lno = list(g = dnorm, psi = function(z) z,
             cuts = c(-12, 0, 12), med = 0, mad = qnorm(0.75)),
  llo = list(g = dlogis, psi = function(z) tanh(z / 2),
             cuts = c(-80, 0, 80), med = 0, mad = log(3)))

## Constants A_lambda, a_lambda, kappa_g, Sigma_lambda and the integral of
## g^(1 + lambda), which is needed for the objective function.
constants <- function(fam, lambda) {
  f <- fams[[fam]]
  int <- function(h) sum(sapply(seq_len(length(f$cuts) - 1), function(j)
    integrate(h, f$cuts[j], f$cuts[j + 1], rel.tol = 1e-12, subdivisions = 2000L)$value))
  r <- function(z, i) if (i == 1) f$psi(z) else 1 - z * f$psi(z)
  el <- function(i, j, t) int(function(z) r(z, i) * r(z, j) * f$g(z)^(1 + t))
  A <- function(t) matrix(c(el(1, 1, t), el(1, 2, t), el(1, 2, t), el(2, 2, t)), 2, 2)
  a <- sapply(1:2, function(i) int(function(z) r(z, i) * f$g(z)^(1 + lambda)))
  A1 <- A(lambda); A2 <- A(2 * lambda)
  list(A = A1, a = a, M = int(function(z) f$g(z)^(1 + lambda)),
       kappa = A2[1, 1] / A1[1, 1]^2,
       Sigma = solve(A1) %*% (A2 - tcrossprod(a)) %*% solve(A1))
}

## ------------------------------------------------- scoring, one variable
## th = c(g1, g0c, beta), with g0c the intercept for the centred variable vc
step <- function(th, vc, y, lambda, fam, cst) {
  f <- fams[[fam]]; beta <- th[3]
  z <- beta * (y - th[2] - vc * th[1])
  q <- f$g(z)^lambda
  r1 <- f$psi(z); r2 <- 1 - z * f$psi(z)
  d1 <- sum(vc * r1 * q) / sum(vc^2) / (beta * cst$A[1, 1])
  d2 <- c(1 / beta, beta) * solve(cst$A, c(mean(r1 * q) - cst$a[1], mean(r2 * q) - cst$a[2]))
  h <- 1
  while (beta + h * d2[2] <= 0) h <- h / 2          # beta must remain positive
  th + h * c(d1, d2)
}
iterate <- function(th, vc, y, lambda, fam, cst, tol = 1e-11, maxit = 1000) {
  for (m in seq_len(maxit)) {
    new <- step(th, vc, y, lambda, fam, cst)
    if (any(!is.finite(new))) return(list(par = rep(NA, 3), iter = m, conv = FALSE))
    if (max(abs(new - th)) < tol) return(list(par = new, iter = m, conv = TRUE))
    th <- new
  }
  list(par = th, iter = maxit, conv = FALSE)
}
## Robust initial estimator: Theil-Sen slope, and median and MAD of the
## residuals standardized with the median and the MAD of the density g
## (for the extreme value density, the estimators of Olive, 2006).
initial <- function(vc, y, fam) {
  f <- fams[[fam]]; n <- length(y)
  ij <- which(upper.tri(matrix(0, n, n)), arr.ind = TRUE)
  dv <- vc[ij[, 2]] - vc[ij[, 1]]
  g1 <- median(((y[ij[, 2]] - y[ij[, 1]]) / dv)[dv != 0])
  res <- y - vc * g1
  sigma <- mad(res, constant = 1) / f$mad
  c(g1, median(res) - sigma * f$med, 1 / sigma)
}
scoring <- function(vc, y, lambda, fam, cst) iterate(initial(vc, y, fam), vc, y, lambda, fam, cst)

## --------------------------------- objective function and its minimization
objective <- function(par, vc, y, lambda, fam, cst) {
  beta <- exp(par[3]); z <- beta * (y - par[2] - vc * par[1])
  mean(beta^lambda * cst$M - (1 + 1 / lambda) * (beta * fams[[fam]]$g(z))^lambda)
}
obj.at <- function(th, vc, y, lambda, fam, cst)
  objective(c(th[1:2], log(th[3])), vc, y, lambda, fam, cst)
full <- function(start, vc, y, lambda, fam, cst) {
  op <- function(s, method, maxit) optim(s, objective, vc = vc, y = y, lambda = lambda,
                                         fam = fam, cst = cst, method = method,
                                         control = list(maxit = maxit, reltol = 1e-15))
  o <- op(op(op(c(start[1:2], log(start[3])), "BFGS", 1000)$par, "Nelder-Mead", 20000)$par,
          "BFGS", 2000)
  c(o$par[1:2], exp(o$par[3]))
}
## the full optimization starts from least squares and from the robust
## initial estimator, and the solution with the smallest objective is kept
full2 <- function(vc, y, lambda, fam, cst) {
  ls <- lm.fit(cbind(vc, 1), y)
  s1 <- c(unname(ls$coefficients), 1 / sd(ls$residuals))
  c1 <- full(s1, vc, y, lambda, fam, cst)
  c2 <- full(initial(vc, y, fam), vc, y, lambda, fam, cst)
  if (obj.at(c1, vc, y, lambda, fam, cst) <= obj.at(c2, vc, y, lambda, fam, cst)) c1 else c2
}

lambdas <- c(0.2, 0.5)
csts <- list()
for (fam in names(fams)) for (lambda in lambdas)
  csts[[paste(fam, lambda)]] <- constants(fam, lambda)
cat("\nConstants\n")
print(t(sapply(names(csts), function(k) c(kappa = csts[[k]]$kappa,
                                           Sigma11 = csts[[k]]$Sigma[1, 1],
                                           Sigma22 = csts[[k]]$Sigma[2, 2]))), digits = 6)

## =================================================================== Part A
green <- list(
  "0.1"  = c(1676, 2213, 2283, 2297, 2320, 2412, 2491, 2527, 2599, 2693, 2804, 2861),
  "1"    = c(1895, 1908, 2178, 2299, 2381, 2422, 2441, 2458, 2476, 2528, 2560, 2970),
  "10"   = c(2271, 2357, 2458, 2536, 2705, 2783, 2790, 2827, 2837, 2875, 2887, 2899),
  "100"  = c(1997, 2068, 2076, 2325, 2384, 2752, 2799, 2845, 2899, 2922, 3098, 3162),
  "1000" = c(2540, 2544, 2606, 2690, 2863, 3007, 3024, 3068, 3126, 3156, 3176, 3685))
y <- log(unlist(green, use.names = FALSE))
x <- log(rep(as.numeric(names(green)), lengths(green)))
vc <- x - mean(x)
cat("\n================ Part A: data of Green, n =", length(y), "\n")
resA <- NULL
for (fam in names(fams)) for (lambda in lambdas) {
  cst <- csts[[paste(fam, lambda)]]
  sc <- scoring(vc, y, lambda, fam, cst)
  fu <- full2(vc, y, lambda, fam, cst)
  resA <- rbind(resA, data.frame(fam = fam, lambda = lambda, iter = sc$iter, conv = sc$conv,
    g1 = sc$par[1], g0 = sc$par[2] - mean(x) * sc$par[1], beta = sc$par[3],
    max.diff = max(abs(sc$par - fu)),
    obj.scoring = obj.at(sc$par, vc, y, lambda, fam, cst),
    obj.full = obj.at(fu, vc, y, lambda, fam, cst)))
}
print(format(resA, digits = 7), row.names = FALSE)

## =================================================================== Part B
## n = 64, explanatory variable equally spaced in [-3, 3], g0 = 1, g1 = 0.1,
## beta = 0.8, and the five first observations with 7 subtracted from log X.
set.seed(20261128)
R <- 200
cat("\n================ Part B: simulated samples with contamination, R =", R, "\n")
for (fam in c("lno", "llo")) {
  lambda <- 0.5; cst <- csts[[paste(fam, lambda)]]
  v <- seq(-3, 3, length.out = 64); vc <- v - mean(v)
  out <- t(sapply(seq_len(R), function(r) {
    e <- if (fam == "lno") rnorm(64) else rlogis(64)
    y <- 1 + 0.1 * v + e / 0.8; y[1:5] <- y[1:5] - 7
    sc <- scoring(vc, y, lambda, fam, cst)
    fu <- full2(vc, y, lambda, fam, cst)
    c(conv = sc$conv, iter = sc$iter, diff = max(abs(sc$par - fu)),
      dobj = obj.at(sc$par, vc, y, lambda, fam, cst) - obj.at(fu, vc, y, lambda, fam, cst))
  }))
  cat("\n", fam, " lambda =", lambda, "\n")
  cat("Samples without convergence:", sum(out[, "conv"] == 0), "\n")
  cat("Iterations, median and maximum:", median(out[, "iter"]), max(out[, "iter"]), "\n")
  cat("Largest difference with the full optimization:",
      format(max(out[, "diff"], na.rm = TRUE), digits = 3), "\n")
  cat("Samples with difference above 1e-5:", sum(out[, "diff"] > 1e-5, na.rm = TRUE),
      "  and among them, with a smaller objective for the scoring:",
      sum(out[, "diff"] > 1e-5 & out[, "dobj"] < 0, na.rm = TRUE), "\n")
}

## =================================================================== Part C
## The data folder, with its full path in the two computers in which the
## scripts are run (users NMA and nimar). The first one which exists is used.
folders <- c(
  r"(C:\Users\NMA\OneDrive - Universidad Complutense de Madrid (UCM)\rayleigh\log-logistic)",
  r"(C:\Users\nimar\OneDrive - Universidad Complutense de Madrid (UCM)\rayleigh\log-logistic)")
folder <- folders[dir.exists(folders)][1]
if (is.na(folder)) stop("The data folder has not been found in this computer.")
file <- file.path(folder, "rainfall.csv")
saved.file <- file.path(folder, "rainfall_trend_results.csv")
cat("\nData folder:", folder, "\n")
cat("rainfall.csv found:", file.exists(file),
    "  rainfall_trend_results.csv found:", file.exists(saved.file), "\n")
d <- read.csv(file, stringsAsFactors = FALSE, check.names = FALSE)
months <- c("JAN", "FEB", "MAR", "APR", "MAY", "JUN", "JUL", "AUG", "SEP",
            "OCT", "NOV", "DEC")
d <- d[d$YEAR >= 1951 & d$YEAR <= 2014, ]
d$SUBDIVISION <- toupper(trimws(d$SUBDIVISION))
saved <- if (file.exists(saved.file)) read.csv(saved.file, stringsAsFactors = FALSE) else NULL
if (is.null(saved)) cat("\nThe file of saved estimates has not been found: no comparison.\n")

cat("\n================ Part C: rainfall, trend model\n")
resC <- NULL
for (s in sort(unique(d$SUBDIVISION))) for (m in months) {
  x <- d[d$SUBDIVISION == s, m]; yr <- d$YEAR[d$SUBDIVISION == s]
  ok <- !is.na(x) & x > 0
  x <- x[ok]; yr <- yr[ok]; n <- length(x)
  if (n < 30) next
  y <- log(x); t <- (yr - mean(yr)) / 10
  for (fam in c("wei", "lno")) for (lambda in lambdas) {
    cst <- csts[[paste(fam, lambda)]]
    sc <- scoring(t, y, lambda, fam, cst)
    row <- data.frame(subdivision = s, month = m, n = n, fam = fam, lambda = lambda,
                      conv = sc$conv, iter = sc$iter, g1 = sc$par[1], beta = sc$par[3],
                      d.g1 = NA, d.beta = NA, dobj = NA, stringsAsFactors = FALSE)
    if (!is.null(saved)) {
      k <- which(saved$subdivision == s & saved$month == m)
      nm <- paste0(fam, ".c0.t", lambda)
      if (length(k) == 1 && sc$conv) {
        sg1 <- saved[k, paste0(nm, ".g1")]; sb <- saved[k, paste0(nm, ".beta")]
        row$d.g1 <- sc$par[1] - sg1; row$d.beta <- sc$par[3] - sb
        ## objective at the saved estimates, with the intercept which minimizes it
        o <- optimize(function(g0) obj.at(c(sg1, g0, sb), t, y, lambda, fam, cst),
                      range(y), tol = 1e-10)$objective
        row$dobj <- obj.at(sc$par, t, y, lambda, fam, cst) - o
      }
    }
    resC <- rbind(resC, row)
  }
}
write.csv(resC, file.path(dirname(file), "rainfall_scoring_check.csv"), row.names = FALSE)
for (fam in c("wei", "lno")) for (lambda in lambdas) {
  r <- resC[resC$fam == fam & resC$lambda == lambda, ]
  cat("\n", fam, " lambda =", lambda, "  series:", nrow(r), "\n")
  cat("Series without convergence:", sum(!r$conv), "\n")
  cat("Iterations, quartiles and maximum:", quantile(r$iter[r$conv], c(0.25, 0.5, 0.75)),
      max(r$iter[r$conv]), "\n")
  cat("Smallest estimate of beta:", format(min(r$beta, na.rm = TRUE), digits = 4), "\n")
  if (!is.null(saved)) {
    dd <- pmax(abs(r$d.g1), abs(r$d.beta))
    cat("Largest difference with the saved estimates, g1:",
        format(max(abs(r$d.g1), na.rm = TRUE), digits = 3),
        "  beta:", format(max(abs(r$d.beta), na.rm = TRUE), digits = 3), "\n")
    cat("Series with difference above 1e-4:", sum(dd > 1e-4, na.rm = TRUE),
        "  and among them, with a smaller objective for the scoring:",
        sum(dd > 1e-4 & r$dobj < 0, na.rm = TRUE), "\n")
  }
}
if (any(!resC$conv)) {
  cat("\nSeries without convergence\n")
  print(resC[!resC$conv, c("subdivision", "month", "n", "fam", "lambda", "iter")], row.names = FALSE)
}
