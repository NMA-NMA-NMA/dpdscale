## Monthly rainfall of the 36 meteorological subdivisions of India: Weibull
## and lognormal fits with the MLE and with the minimum DPD estimators on
## the original scale (c = 1) and on the logarithmic scale (c = 0).
## Data and setting of Hazra and Ghosh (arXiv:1909.08035): years 1951-2014,
## one series for each subdivision and month, zeros (dry months) excluded.
##
## The file has to be downloaded from https://data.gov.in, catalog
## "Area Weighted Monthly, Seasonal And Annual Rainfall (in mm) For 36
## Meteorological Subdivisions" (or "Sub Divisional Monthly Rainfall from
## 1901 to 2017"), as a csv file with one row for each subdivision and year
## and one column for each month.
## No packages are required. tau is the tuning parameter of the DPD.

file <- r"(C:\Users\NMA\OneDrive - Universidad Complutense de Madrid (UCM)\rayleigh\log-logistic\rainfall.csv)"
d <- read.csv(file, stringsAsFactors = FALSE, check.names = FALSE)
cat("Columns of the file:\n"); print(names(d))
cat("First rows:\n"); print(head(d, 3))

## ----------------------------------------- identification of columns
nm <- toupper(trimws(names(d)))
months <- c("JAN", "FEB", "MAR", "APR", "MAY", "JUN", "JUL", "AUG", "SEP",
            "OCT", "NOV", "DEC")
## a month column is the first one whose name starts with the three letters
## and does not contain a hyphen (to exclude the seasons, as "Jan-Feb")
col.month <- sapply(months, function(m)
  which(substr(nm, 1, 3) == m & !grepl("-", nm, fixed = TRUE))[1])
col.year <- which(grepl("YEAR", nm))[1]
col.sub  <- which(grepl("SUBDIV|SUB-DIV|SUB_DIV|SUB DIV", nm))[1]
if (is.na(col.sub)) col.sub <- which(sapply(d, is.character))[1]
cat("\nColumn of the subdivision:", names(d)[col.sub],
    "\nColumn of the year:", names(d)[col.year],
    "\nColumns of the months:", names(d)[col.month], "\n")
stopifnot(!is.na(col.sub), !is.na(col.year), !any(is.na(col.month)))

year <- suppressWarnings(as.numeric(d[[col.year]]))
keep <- !is.na(year) & year >= 1951 & year <= 2014
sub  <- toupper(trimws(d[[col.sub]]))[keep]
rain <- sapply(col.month, function(j) suppressWarnings(as.numeric(d[[j]])))[keep, ]
colnames(rain) <- months
cat("\nSubdivisions:", length(unique(sub)), " rows used:", nrow(rain), "\n")
print(sort(unique(sub)))

## ------------------------------------------------ estimators
## All the functions receive y = log x. The observations are centred at
## their median before the optimization, which does not change the
## estimators (equivariance under the changes of the units of measurement).
## Weibull: mu = log(scale parameter), beta = shape parameter.
obj.wei <- function(par, y, tau, c) {
  mu <- par[1]; beta <- exp(par[2]); z <- beta * (y - mu)
  if (tau == 0) return(-mean(log(beta) + z - exp(z)))
  a <- 1 + tau - c * tau / beta
  if (a <= 0) return(1e10)
  beta^tau * exp(-c * tau * mu) * gamma(a) / (1 + tau)^a -
    (1 + 1 / tau) * mean((beta * exp(z - exp(z)))^tau * exp(-c * tau * y))
}
## Lognormal: mu and sigma are the mean and the standard deviation of log X.
obj.lno <- function(par, y, tau, c) {
  mu <- par[1]; sigma <- exp(par[2]); z <- (y - mu) / sigma
  if (tau == 0) return(mean(log(sigma) + z^2 / 2))
  k <- (2 * pi)^(-tau / 2) * sigma^(-tau)
  k * exp(-c * tau * mu + c^2 * tau^2 * sigma^2 / (2 * (1 + tau))) / sqrt(1 + tau) -
    (1 + 1 / tau) * k * mean(exp(-tau * z^2 / 2 - c * tau * y))
}
## starting values from the quartiles
start.wei <- function(y) {
  q <- quantile(y, c(0.25, 0.5, 0.75), names = FALSE)
  b <- (log(log(4)) - log(-log(0.75))) / max(q[3] - q[1], 1e-6)
  c(q[2] - log(log(2)) / b, log(b))
}
start.lno <- function(y) c(median(y), log(max(mad(y), 1e-6)))
## Refined minimisation: BFGS, then Nelder-Mead and BFGS again with a much
## smaller tolerance. BFGS alone can stop before the minimum, because the
## objective function is very flat in some directions (found with the
## insulating fluid data on 26 November 2026).
refined <- function(s, fn, ...) {
  op <- function(s, method, maxit) optim(s, fn, ..., method = method,
                                         control = list(maxit = maxit, reltol = 1e-15))
  op(op(op(s, "BFGS", 1000)$par, "Nelder-Mead", 20000)$par, "BFGS", 2000)
}
est <- function(y, obj, start, tau, c) {
  m <- median(y); y0 <- y - m
  o <- try(refined(start(y0), obj, y = y0, tau = tau, c = c), silent = TRUE)
  if (inherits(o, "try-error") || o$convergence != 0) return(c(NA, NA))
  c(o$par[1] + m, exp(o$par[2]))
}

## ------------------------------------------------------ all the series
settings <- list(c(0, 0), c(0.2, 1), c(0.2, 0), c(0.5, 1), c(0.5, 0))
lab <- c("ML", "c1.t02", "c0.t02", "c1.t05", "c0.t05")
res <- NULL
for (s in sort(unique(sub))) for (m in months) {
  x <- rain[sub == s, m]
  x <- x[!is.na(x)]
  n.all <- length(x); x <- x[x > 0]; n <- length(x)
  if (n < 30) next
  y <- log(x)
  w <- sapply(settings, function(u) est(y, obj.wei, start.wei, u[1], u[2]))
  l <- sapply(settings, function(u) est(y, obj.lno, start.lno, u[1], u[2]))
  row <- data.frame(subdivision = s, month = m, n = n, zeros = n.all - n,
                    min = min(x), median = median(x), max = max(x),
                    stringsAsFactors = FALSE)
  row[paste0("wei.beta.", lab)]  <- as.list(unname(w[2, ]))
  row[paste0("wei.mu.", lab)]    <- as.list(unname(w[1, ]))
  row[paste0("lno.sigma.", lab)] <- as.list(unname(l[2, ]))
  row[paste0("lno.mu.", lab)]    <- as.list(unname(l[1, ]))
  res <- rbind(res, row)
}
cat("\nNumber of series with at least 30 positive observations:", nrow(res), "\n")
out <- file.path(dirname(file), "rainfall_results.csv")
write.csv(res, out, row.names = FALSE)
cat("All the results have been written to", out, "\n")

## ------------------------------------------------------ Table 1
## The four lognormal cases of Section 4.3 of Hazra and Ghosh (2024, Sankhya B).
## Their series are detrended, so that only sigma is comparable: their MLE of
## sigma are 0.4573, 0.2254, 0.4382 and 0.3543 (Table 5 of that paper).
cases <- list(c("ARUNACHAL", "AUG"), c("CHHATTISGARH|CHATTISGARH", "JUL"),
              c("TAMIL", "MAY"), c("UTTARA", "AUG"))
cat("\nTable 1. Lognormal fits of the four cases of Hazra and Ghosh.\n")
for (k in cases) {
  i <- which(grepl(k[1], res$subdivision) & res$month == k[2])
  if (length(i) == 0) { cat("Not found:", k, "\n"); next }
  print(cbind(res[i, c("subdivision", "month", "n", "min", "median")],
              round(res[i, c(paste0("lno.mu.", lab), paste0("lno.sigma.", lab))], 4)),
        row.names = FALSE)
}

## ------------------------------------------------------ Table 2
## Distribution over the series of the ratios between the estimates of the
## Weibull shape parameter and of the lognormal sigma.
ratio <- function(a, b) res[[a]] / res[[b]]
R <- data.frame(
  wei.c0.ML = ratio("wei.beta.c0.t05", "wei.beta.ML"),
  wei.c1.ML = ratio("wei.beta.c1.t05", "wei.beta.ML"),
  wei.c0.c1 = ratio("wei.beta.c0.t05", "wei.beta.c1.t05"),
  lno.c0.ML = ratio("lno.sigma.c0.t05", "lno.sigma.ML"),
  lno.c1.ML = ratio("lno.sigma.c1.t05", "lno.sigma.ML"),
  lno.c0.c1 = ratio("lno.sigma.c0.t05", "lno.sigma.c1.t05"))
cat("\nTable 2. Quantiles of the ratios of estimates, tau = 0.5",
    "(Weibull shape and lognormal sigma).\n")
print(round(sapply(R, quantile, probs = c(0, 0.05, 0.25, 0.5, 0.75, 0.95, 1),
                   na.rm = TRUE), 3))
cat("\nNumber of series in which the ratio differs from 1 in more than 20%:\n")
print(sapply(R, function(r) sum(abs(log(r)) > log(1.2), na.rm = TRUE)))
cat("Failures of the optimization (NA):\n")
print(sapply(R, function(r) sum(is.na(r))))
cat("\nMLE of the Weibull shape parameter over the series:\n")
print(round(quantile(res$wei.beta.ML, c(0, 0.05, 0.25, 0.5, 0.75, 0.95, 1),
                     na.rm = TRUE), 3))

## ------------------------------------------------------ Table 3
## Series in which the logarithmic scale and the MLE differ most, and
## series in which the two scales differ most (Weibull shape, tau = 0.5).
show <- function(o, title) {
  cat("\n", title, "\n", sep = "")
  print(cbind(res[o, c("subdivision", "month", "n", "zeros", "min", "median", "max")],
              round(res[o, paste0("wei.beta.", lab)], 3)), row.names = FALSE)
}
show(order(-abs(log(R$wei.c0.ML)))[1:15],
     "Table 3a. Largest differences between c = 0 (tau = 0.5) and the MLE.")
show(order(-abs(log(R$wei.c0.c1)))[1:15],
     "Table 3b. Largest differences between c = 0 and c = 1 (tau = 0.5).")

## ------------------------------------------------------ Table 3c
## Series in which the logarithmic scale gives the largest shape parameter
## with respect to the original scale (small observations), with the
## estimates of the lognormal sigma for the same series.
o <- order(-R$wei.c0.c1)[1:10]
cat("\nTable 3c. Largest ratios between c = 0 and c = 1 (tau = 0.5).\n")
print(cbind(res[o, c("subdivision", "month", "n", "zeros", "min", "median", "max")],
            round(res[o, c("wei.beta.ML", "wei.beta.c1.t05", "wei.beta.c0.t05",
                           "lno.sigma.ML", "lno.sigma.c1.t05", "lno.sigma.c0.t05")], 3)),
      row.names = FALSE)

## ------------------------------------------------------ Table 4
## Number of series with an estimated Weibull shape parameter below 1,
## the case beta <= c in which the influence function of the minimum DPD
## estimator on the original scale is not bounded, by month.
cat("\nTable 4. Series with estimated Weibull shape parameter below 1.\n")
print(c(series = nrow(res), ML = sum(res$wei.beta.ML < 1),
        c0.t02 = sum(res$wei.beta.c0.t02 < 1, na.rm = TRUE),
        c0.t05 = sum(res$wei.beta.c0.t05 < 1, na.rm = TRUE)))
print(table(factor(res$month[res$wei.beta.ML < 1], levels = months)))

## ------------------------------------------------------ Table 5
## Smallest and largest observations of three of the series of Table 3c.
for (k in list(c("JAMMU", "DEC"), c("UTTARAKHAND", "JAN"), c("PUNJAB", "JAN"))) {
  x <- sort(rain[grepl(k[1], sub), k[2]])
  cat("\n", k, ": smallest", head(x, 8), " largest", tail(x, 3), "\n")
}
