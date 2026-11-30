## Checks derived from the books and papers reviewed on 26 November 2026
## for the article "The scale of the response in minimum density power
## divergence estimation for log-location-scale regression models".
## Each part prints what is being checked and what is expected.
##
##   Part A. The data set ifluid of the package survival against the table
##           of Nelson (1990, Table 3.1, p. 129), checked value by value
##           with the book.
##   Part B. The maximum likelihood fits published for these data:
##           Nelson (1990, Chapter 5, SAS output) for the Weibull model and
##           Bagdonavicius, Kruopis and Nikulin (2011, Example 5.5) for the
##           exponential model.
##   Part C. Unexplained difference of Part 2a of checks_pending.R
##           (g1 = -27.9845 against -27.9226 in the original scale). In
##           theory both rows are the same estimator, so that one of the
##           two optimisations did not reach the minimum.
##   Part D. Data of Green (1984, JRSS B, Table 2): least squares and
##           maximum likelihood published by Green, and comparison of the
##           scales c = 0 and c = 1. Conjecture to be checked: as the shape
##           is about 9.4, the two scales give almost the same estimates.
##
## tau is the tuning parameter of the DPD (tau = 0 is the MLE) and cc the
## scale (cc = 0 logarithmic, cc = 1 original). The package survival is
## used in Parts A and B only (it is installed with R). Everything takes a
## few seconds.

## ---------------------------------------------------- common functions
## Model: log X_i = g0 + g1 t_i + eps_i / beta. fam = "wei" (extreme value
## density) or "lno" (normal density, beta = 1 / sigma).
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
## Returns c(g0, g1, beta). No centring of y is used here, so that the
## transformations of Part 2 are applied to exactly the same procedure.
fit.reg <- function(t, y, tau, cc, fam) {
  run <- function(s) try(optim(s, obj.reg, t = t, y = y, tau = tau, cc = cc, fam = fam,
                               method = "BFGS", control = list(maxit = 1000, reltol = 1e-13)),
                         silent = TRUE)
  ls <- lm.fit(cbind(1, t), y)
  s.ls <- c(unname(ls$coefficients), log(1 / sd(ls$residuals)))
  if (tau == 0) {
    cand <- list(run(s.ls))
  } else {
    o0 <- run(s.ls)                                  # MLE-type start
    s.ml <- fit.reg(t, y, 0, 0, fam)
    cand <- list(o0, run(c(s.ml[1:2], log(s.ml[3]))))
  }
  ok <- sapply(cand, function(o) !inherits(o, "try-error") && is.finite(o$value))
  if (!any(ok)) return(rep(NA, 3))
  cand <- cand[ok]
  o <- cand[[which.min(sapply(cand, function(o) o$value))]]
  c(o$par[1], o$par[2], exp(o$par[3]))
}

## ------------------------------------------------------------ data
fluid <- list(
  "26" = c(5.79, 1579.52, 2323.7),
  "28" = c(68.85, 426.07, 110.29, 108.29, 1067.6),
  "30" = c(17.05, 22.66, 21.02, 175.88, 139.07, 144.12, 20.46, 43.40, 194.90, 47.30, 7.74),
  "32" = c(0.40, 82.85, 9.88, 89.29, 215.10, 2.75, 0.79, 15.93, 3.91, 0.27, 0.69, 100.58,
           27.80, 13.95, 53.24),
  "34" = c(0.96, 4.15, 0.19, 0.78, 8.01, 31.75, 7.35, 6.50, 8.27, 33.91, 32.52, 3.16, 4.85,
           2.78, 4.67, 1.31, 12.06, 36.71, 72.89),
  "36" = c(1.97, 0.59, 2.58, 1.69, 2.71, 25.50, 0.35, 0.99, 3.99, 3.67, 2.07, 0.96, 5.35,
           2.90, 13.77),
  "38" = c(0.47, 0.73, 1.40, 0.74, 0.39, 1.13, 0.09, 2.38))
time <- unlist(fluid, use.names = FALSE)
volt <- rep(as.numeric(names(fluid)), lengths(fluid))
y <- log(time); t <- log(volt) - mean(log(volt)); n <- length(y)


## ============================================================ Part A
cat("\n===== Part A. survival::ifluid against the table of Nelson =====\n")
cat("Expected: 76 rows and TRUE for the seven voltages. In that case the times\n",
    "of the package are in minutes, as in Nelson, and the word 'hours' of the\n",
    "manual of the package is a misprint.\n")
has.surv <- requireNamespace("survival", quietly = TRUE)
if (has.surv) {
  e <- new.env()
  suppressWarnings(utils::data("reliability", package = "survival", envir = e))
  ifl <- if (exists("ifluid", envir = e)) get("ifluid", envir = e) else
    tryCatch(get("ifluid", envir = asNamespace("survival")), error = function(err) NULL)
  if (is.null(ifl)) {
    cat("The data set ifluid has not been found in this version of survival.\n")
  } else {
    cat("Rows:", nrow(ifl), "  Columns:", paste(names(ifl), collapse = ", "), "\n")
    pkg <- split(ifl$time, ifl$voltage)
    same <- sapply(names(fluid), function(k)
      isTRUE(all.equal(sort(pkg[[k]]), sort(fluid[[k]]))))
    print(same)
    for (k in names(fluid)[!same]) {
      cat("Voltage", k, "\n  package:", sort(pkg[[k]]), "\n  Nelson: ", sort(fluid[[k]]), "\n")
    }
  }
} else cat("The package survival is not installed: Part A has not been done.\n")

## ============================================================ Part B
cat("\n===== Part B. Published maximum likelihood fits =====\n")
lv <- log(volt)                       # not centred, as in the published fits
f <- fit.reg(lv, y, 0, 0, "wei")
## log-likelihood of the logarithms of the times (the one I expect SAS to
## report) and of the times themselves (the one reported by survreg)
ll <- -n * obj.reg(c(f[1:2], log(f[3])), lv, y, 0, 0, "wei")
## standard errors from the numerical Hessian of minus the log-likelihood
H <- optimHess(c(f[1:2], f[3]), function(p)
  n * obj.reg(c(p[1:2], log(p[3])), lv, y, 0, 0, "wei"))
se <- sqrt(diag(solve(H)))
tabB <- rbind("this script" = c(f[1], f[2], se[2], 1 / f[3], f[3],
                                 f[3] - qnorm(0.975) * se[3], f[3] + qnorm(0.975) * se[3], ll),
              "Nelson (SAS)" = c(64.84719, -17.72958, 1.606833, 1.287739, 0.7766,
                                 0.6535, 0.9228, -137.7476))
colnames(tabB) <- c("intercept", "log voltage", "s.e.", "scale", "beta",
                    "lower", "upper", "log-lik")
cat("\nWeibull model with the inverse power law. Expected: the two rows equal,\n",
    "except perhaps the limits for beta, because I do not know whether SAS\n",
    "computes them for beta or for log(scale).\n")
print(round(tabB, 4))
cat("\nLog-likelihood of the times themselves:", round(ll - sum(y), 4), "\n")
cat("Limits for beta computed through log(beta):",
    round(f[3] * exp(c(-1, 1) * qnorm(0.975) * se[3] / f[3]), 4), "\n")
## exponential model (beta = 1): closed form of the score is not available,
## so that the log-likelihood is maximised directly
ne <- function(p) -sum(-(p[1] + p[2] * lv) - time * exp(-(p[1] + p[2] * lv)))
oe <- optim(c(f[1], f[2]), ne, method = "BFGS", control = list(reltol = 1e-13))
cat("\nExponential model with the inverse power law.\n",
    "Expected (Bagdonavicius, Kruopis and Nikulin): 64.9114 and -17.7039.\n",
    "This script:", round(oe$par, 4), "\n")
if (has.surv) {
  cat("\nThe same two fits with survival::survreg, as a third source.\n")
  d <- data.frame(time = time, lv = lv)
  s1 <- survival::survreg(survival::Surv(time) ~ lv, data = d, dist = "weibull")
  s2 <- survival::survreg(survival::Surv(time) ~ lv, data = d, dist = "exponential")
  cat("Weibull:    ", round(c(coef(s1), scale = s1$scale, loglik = s1$loglik[2]), 4), "\n")
  cat("Exponential:", round(coef(s2), 4), "\n")
}

## ============================================================ Part C
cat("\n===== Part C. Difference found in Part 2a of checks_pending.R =====\n")
cat("The estimator of the scale c = 1 with the data a x^b is, in theory, the\n",
    "transformed estimator of the scale c b = 2 with the data x. The objective\n",
    "function of the scale 2 with the original data is evaluated at the two\n",
    "solutions. The smaller value is the better minimum. Expected after the\n",
    "refinement: the two rows equal to four decimals. If they remain different\n",
    "there are two local minima and the article has to say which one is taken.\n")
t <- log(volt) - mean(log(volt)); a <- 3; b <- 2; tau <- 0.5
f2 <- fit.reg(t, log(a) + b * y, tau, 1, "wei")       # scale 1, transformed data
fb <- fit.reg(t, y, tau, 2, "wei")                    # scale 2, original data
back <- c((f2[1] - log(a)) / b, f2[2] / b, f2[3] * b) # f2 written for the data x
ob <- function(p) obj.reg(c(p[1:2], log(p[3])), t, y, tau, 2, "wei")
refine <- function(p) {
  o <- optim(c(p[1:2], log(p[3])), obj.reg, t = t, y = y, tau = tau, cc = 2, fam = "wei",
             method = "Nelder-Mead", control = list(maxit = 20000, reltol = 1e-15))
  o <- optim(o$par, obj.reg, t = t, y = y, tau = tau, cc = 2, fam = "wei",
             method = "BFGS", control = list(maxit = 2000, reltol = 1e-15))
  c(o$par[1:2], exp(o$par[3]))
}
r1 <- refine(back); r2 <- refine(fb)
tabC <- rbind("from the transformed data"          = c(back, ob(back)),
              "from the scale c b"                 = c(fb, ob(fb)),
              "refined, first starting point"      = c(r1, ob(r1)),
              "refined, second starting point"     = c(r2, ob(r2)))
colnames(tabC) <- c("g0", "g1", "beta", "objective (scale 2)")
print(tabC, digits = 8)
cat("\nIn the units of Part 2a (g1 multiplied by b):", round(b * c(r1[2], r2[2]), 4), "\n")
cat("Condition for a finite objective, beta (1 + tau) > c tau, with c = 2:",
    "beta >", round(2 * tau / (1 + tau), 4), "\n")
cat("Condition for a finite matrix K, beta (1 + 2 tau) > 2 c tau, with c = 2:",
    "beta >", round(4 * tau / (1 + 2 * tau), 4), "\n")

## ============================================================ Part D
cat("\n===== Part D. Data of Green (1984, Table 2) =====\n")
green <- list(
  "0.1"  = c(1676, 2213, 2283, 2297, 2320, 2412, 2491, 2527, 2599, 2693, 2804, 2861),
  "1"    = c(1895, 1908, 2178, 2299, 2381, 2422, 2441, 2458, 2476, 2528, 2560, 2970),
  "10"   = c(2271, 2357, 2458, 2536, 2705, 2783, 2790, 2827, 2837, 2875, 2887, 2899),
  "100"  = c(1997, 2068, 2076, 2325, 2384, 2752, 2799, 2845, 2899, 2922, 3098, 3162),
  "1000" = c(2540, 2544, 2606, 2690, 2863, 3007, 3024, 3068, 3126, 3156, 3176, 3685))
stress <- unlist(green, use.names = FALSE)
rate <- rep(as.numeric(names(green)), lengths(green))
yg <- log(stress); xg <- log(rate); ng <- length(yg)
ls <- lm.fit(cbind(1, xg), yg)
cat("\nLeast squares for the logarithms. Expected (Green, Table 3):\n",
    "7.8089, 0.021115 and 0.12887.\n This script:",
    round(c(ls$coefficients, sqrt(mean(ls$residuals^2))), 5), "\n")
fg <- fit.reg(xg, yg, 0, 0, "wei")
cat("\nMaximum likelihood, extreme value errors. Expected (Green, Table 3):\n",
    "7.8667, 0.021867 and 0.10594.\n This script:",
    round(c(fg[1:2], 1 / fg[3]), 5), "  (beta =", round(fg[3], 3), ")\n")
cat("\nMinimum DPD estimators in the two scales. Conjecture: the rows c = 0 and\n",
    "c = 1 are almost equal for each tau, because c / beta is about 0.1.\n",
    "For comparison, with the insulating fluid (beta about 0.8) the shape\n",
    "changed from 0.765 to 1.022 with tau = 0.5.\n")
tabD <- NULL
for (tau in c(0.2, 0.5)) for (cc in c(0, 1)) {
  f <- fit.reg(xg, yg, tau, cc, "wei")
  z <- f[3] * (yg - f[1] - f[2] * xg)
  w <- exp(tau * (z - exp(z))) * exp(-cc * tau * yg); w <- w / max(w)
  tabD <- rbind(tabD, c(tau, cc, f[1], f[2], 1 / f[3], f[3], min(w)))
}
colnames(tabD) <- c("tau", "c", "g0", "g1", "scale", "beta", "smallest weight")
print(round(tabD, 5))
cat("\nThe five smallest weights with tau = 0.5 and c = 0 (stress rate, stress, weight).\n",
    "Green says that a normal regression of the logarithms would suggest several\n",
    "outliers. Small weights for the smallest stresses would agree with it.\n")
f <- fit.reg(xg, yg, 0.5, 0, "wei"); z <- f[3] * (yg - f[1] - f[2] * xg)
w <- exp(0.5 * (z - exp(z))); w <- w / max(w); o <- order(w)[1:5]
print(data.frame(rate = rate[o], stress = stress[o], weight = round(w[o], 4)))
