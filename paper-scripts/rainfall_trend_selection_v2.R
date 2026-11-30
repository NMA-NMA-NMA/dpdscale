## VERSION 2 (26 November 2026): refined minimisation and results written to
## the folder of the data file.
## Monthly rainfall of the 36 meteorological subdivisions of India, 1951-2014.
## Part A: regression of the logarithm of the rainfall on the year with a
##         common shape parameter (Weibull and lognormal), and Wald-type
##         test of the absence of trend.
## Part B: choice of the tuning parameter and of the scale with the
##         leave-one-out Wasserstein criterion of Hazra and Ghosh (2024).
## tau is the tuning parameter of the DPD (tau = 0 is the MLE) and cc the
## scale (cc = 0 logarithmic, cc = 1 original). No packages are required.

file <- r"(C:\Users\NMA\OneDrive - Universidad Complutense de Madrid (UCM)\rayleigh\log-logistic\rainfall.csv)"
d <- read.csv(file, stringsAsFactors = FALSE, check.names = FALSE)
months <- c("JAN", "FEB", "MAR", "APR", "MAY", "JUN", "JUL", "AUG", "SEP",
            "OCT", "NOV", "DEC")
d <- d[d$YEAR >= 1951 & d$YEAR <= 2014, ]
d$SUBDIVISION <- toupper(trimws(d$SUBDIVISION))

## ============================================================ Part A
## Model: log X_i = g0 + g1 t_i + eps_i / beta, with t_i = (year - mean) / 10,
## so that g1 is the change of the location per decade. fam = "wei" (extreme
## value density) or "lno" (normal density, beta = 1 / sigma).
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
## The MLE starts from least squares. The minimum DPD estimators start from
## the MLE and from a fit without trend based on the quartiles, and the
## solution with the smallest objective function is kept.
## Refined minimisation: BFGS, then Nelder-Mead and BFGS again with a much
## smaller tolerance. BFGS alone can stop before the minimum, because the
## objective function is very flat in some directions (found with the
## insulating fluid data on 26 November 2026).
refined <- function(s, fn, ...) {
  op <- function(s, method, maxit) optim(s, fn, ..., method = method,
                                         control = list(maxit = maxit, reltol = 1e-15))
  op(op(op(s, "BFGS", 1000)$par, "Nelder-Mead", 20000)$par, "BFGS", 2000)
}
fit.reg <- function(t, y, tau, cc, fam) {
  m <- median(y); y0 <- y - m
  run <- function(s) try(refined(s, obj.reg, t = t, y = y0, tau = tau, cc = cc, fam = fam),
                         silent = TRUE)
  ls <- lm.fit(cbind(1, t), y0)
  s.ls <- c(unname(ls$coefficients), log(1 / sd(ls$residuals)))
  q <- quantile(y0, c(0.25, 0.5, 0.75), names = FALSE)
  s.q <- c(q[2], 0, log(1.35 / max(q[3] - q[1], 1e-6)))
  if (tau == 0) {
    cand <- list(run(s.ls))
  } else {
    s.ml <- fit.reg(t, y, 0, 0, fam)$raw
    if (any(is.na(s.ml))) s.ml <- s.ls
    cand <- list(run(s.ml), run(s.q))
  }
  ok <- sapply(cand, function(o) !inherits(o, "try-error") && is.finite(o$value))
  if (!any(ok)) return(list(par = rep(NA, 3), raw = rep(NA, 3)))
  cand <- cand[ok]
  o <- cand[[which.min(sapply(cand, function(o) o$value))]]
  list(par = c(o$par[1] + m, o$par[2], exp(o$par[3])), raw = unname(o$par))
}
## Constant of the asymptotic variance of the slope on the logarithmic scale
kappa <- function(tau, fam) {
  if (fam == "lno") return((1 + tau^2 / (1 + 2 * tau))^(3 / 2))
  A <- function(u) gamma(u + 3) / (1 + u)^(u + 3) - 2 * gamma(u + 2) / (1 + u)^(u + 2) +
    gamma(u + 1) / (1 + u)^(u + 1)
  A(2 * tau) / A(tau)^2
}
## Wald-type statistic for g1 = 0 on the logarithmic scale:
## W = n beta^2 g1^2 S_n / kappa(tau), S_n = mean((t_i - mean t)^2).
wald <- function(t, par, tau, fam)
  length(t) * par[3]^2 * par[2]^2 * mean((t - mean(t))^2) / kappa(tau, fam)

resA <- NULL
for (s in sort(unique(d$SUBDIVISION))) for (m in months) {
  x <- d[d$SUBDIVISION == s, m]; yr <- d$YEAR[d$SUBDIVISION == s]
  ok <- !is.na(x) & x > 0
  x <- x[ok]; yr <- yr[ok]; n <- length(x)
  if (n < 30) next
  y <- log(x); t <- (yr - mean(yr)) / 10
  row <- data.frame(subdivision = s, month = m, n = n, stringsAsFactors = FALSE)
  ## least squares on the logarithms, as a classical reference
  l <- summary(lm(y ~ t))$coefficients
  row$ls.g1 <- l[2, 1]; row$ls.p <- l[2, 4]
  for (fam in c("wei", "lno")) {
    for (u in list(c(0, 0), c(0.2, 0), c(0.5, 0), c(0.5, 1))) {
      f <- fit.reg(t, y, u[1], u[2], fam)
      nm <- paste0(fam, ".", if (u[1] == 0) "ML" else paste0("c", u[2], ".t", u[1]))
      row[[paste0(nm, ".g1")]]   <- f$par[2]
      row[[paste0(nm, ".beta")]] <- f$par[3]
      if (u[2] == 0) row[[paste0(nm, ".p")]] <- 1 - pchisq(wald(t, f$par, u[1], fam), 1)
    }
  }
  resA <- rbind(resA, row)
}
outA <- file.path(dirname(file), "rainfall_trend_results.csv")
write.csv(resA, outA, row.names = FALSE)
cat("Series:", nrow(resA), " Results written to", outA, "\n")

pcols <- grep("\\.p$", names(resA), value = TRUE)
cat("\nTable A1. Number of series with a significant trend (Hazra and Ghosh",
    "report 35 and 17 of 432 with the Cox and Stuart test).\n")
print(rbind("5%" = sapply(resA[pcols], function(p) sum(p < 0.05, na.rm = TRUE)),
            "1%" = sapply(resA[pcols], function(p) sum(p < 0.01, na.rm = TRUE)),
            "NA" = sapply(resA[pcols], function(p) sum(is.na(p)))))

cat("\nTable A2. Agreement at the 5% level between the MLE and the logarithmic",
    "scale with tau = 0.5 (rows MLE, columns c = 0).\n")
for (fam in c("wei", "lno")) {
  cat(fam, "\n")
  print(table(MLE = resA[[paste0(fam, ".ML.p")]] < 0.05,
              c0 = resA[[paste0(fam, ".c0.t0.5.p")]] < 0.05))
}

cat("\nTable A3. Series in which the Weibull MLE and the logarithmic scale",
    "(tau = 0.5) lead to different conclusions at the 5% level.\n")
dif <- which((resA$wei.ML.p < 0.05) != (resA$wei.c0.t0.5.p < 0.05))
show <- c("subdivision", "month", "n", "ls.g1", "ls.p", "wei.ML.g1", "wei.ML.p",
          "wei.c0.t0.5.g1", "wei.c0.t0.5.p", "wei.c1.t0.5.g1", "wei.ML.beta",
          "wei.c0.t0.5.beta", "wei.c1.t0.5.beta")
out <- resA[dif, show]; out[-(1:3)] <- round(out[-(1:3)], 3)
print(out, row.names = FALSE)

## ============================================================ Part B
## Leave-one-out Wasserstein criterion, without trend, as in the code of
## Hazra and Ghosh: WD = mean | (i - 0.5) / n - F(x_(i); estimate without
## x_(i)) |. It depends on the observations only through the fitted
## distribution function, so that it is comparable between scales.
obj.one <- function(par, y, tau, cc, fam) obj.reg(c(par[1], 0, par[2]), 0 * y, y, tau, cc, fam)
est.one <- function(y, tau, cc, fam) {
  m <- median(y); y0 <- y - m
  q <- quantile(y0, c(0.25, 0.5, 0.75), names = FALSE)
  s <- if (fam == "wei") {
    b <- (log(log(4)) - log(-log(0.75))) / max(q[3] - q[1], 1e-6)
    c(q[2] - log(log(2)) / b, log(b))
  } else c(q[2], log(1.35 / max(q[3] - q[1], 1e-6)))
  o <- try(refined(s, obj.one, y = y0, tau = tau, cc = cc, fam = fam), silent = TRUE)
  if (inherits(o, "try-error") || !is.finite(o$value)) return(c(NA, NA))
  c(o$par[1] + m, exp(o$par[2]))
}
cdf <- function(y, par, fam) {
  z <- par[2] * (y - par[1])
  if (fam == "wei") 1 - exp(-exp(z)) else pnorm(z)
}
WD <- function(y, tau, cc, fam) {
  y <- sort(y); n <- length(y)
  Fi <- sapply(1:n, function(i) cdf(y[i], est.one(y[-i], tau, cc, fam), fam))
  mean(abs((1:n - 0.5) / n - Fi))
}
series <- list(c("JAMMU & KASHMIR", "DEC"), c("PUNJAB", "JAN"), c("UTTARAKHAND", "DEC"),
               c("LAKSHADWEEP", "APR"), c("BIHAR", "APR"), c("UTTARAKHAND", "JAN"),
               c("KONKAN & GOA", "DEC"), c("WEST RAJASTHAN", "NOV"),
               c("NAGA MANI MIZO TRIPURA", "AUG"))
taus <- seq(0, 1, by = 0.1)
resB <- NULL
for (k in series) {
  x <- d[d$SUBDIVISION == k[1], k[2]]; x <- x[!is.na(x) & x > 0]; y <- log(x)
  for (fam in c("wei", "lno")) {
    w0 <- sapply(taus, function(tau) WD(y, tau, 0, fam))
    w1 <- sapply(taus, function(tau) if (tau == 0) NA else WD(y, tau, 1, fam))
    w1[1] <- w0[1]                                 # tau = 0 is the MLE in both scales
    i0 <- which.min(w0); i1 <- which.min(w1)
    e0 <- est.one(y, taus[i0], 0, fam); e1 <- est.one(y, taus[i1], 1, fam)
    resB <- rbind(resB, data.frame(
      subdivision = k[1], month = k[2], family = fam, WD.ML = w0[1],
      tau.c0 = taus[i0], WD.c0 = w0[i0], beta.c0 = e0[2],
      tau.c1 = taus[i1], WD.c1 = w1[i1], beta.c1 = e1[2],
      chosen = if (w0[i0] <= w1[i1]) "c = 0" else "c = 1", stringsAsFactors = FALSE))
  }
}
num <- sapply(resB, is.numeric); resB[num] <- round(resB[num], 4)
cat("\nTable B. Leave-one-out Wasserstein criterion: optimal tau and minimum",
    "distance in each scale. beta is the shape parameter (1 / sigma for the",
    "lognormal distribution).\n")
print(resB, row.names = FALSE)
write.csv(resB, file.path(dirname(file), "rainfall_selection_results.csv"), row.names = FALSE)
