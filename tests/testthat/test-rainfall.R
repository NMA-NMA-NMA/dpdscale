## The expected values are the ones of the article (Martin, 2026) and of the
## file rainfall_results.csv of rainfall_scales.R, in the folder
## paper-scripts/results of the source repository.
test_that("the rainfall data set gives the 420 series of the article", {
  expect_equal(dim(rainfall), c(4188L, 14L))
  expect_equal(length(unique(rainfall$SUBDIVISION)), 36L)
  d <- subset(rainfall, YEAR >= 1951 & YEAR <= 2014)
  expect_equal(nrow(d), 2301L)
  months <- c("JAN", "FEB", "MAR", "APR", "MAY", "JUN", "JUL", "AUG", "SEP",
              "OCT", "NOV", "DEC")
  npos <- sapply(months, function(m)
    tapply(d[[m]], d$SUBDIVISION, function(x) sum(!is.na(x) & x > 0)))
  expect_equal(sum(npos >= 30), 420L)
  jk <- d$DEC[d$SUBDIVISION == "JAMMU & KASHMIR"]
  expect_equal(jk[!is.na(jk)], jkrain$rainfall)
})

test_that("mdpde reproduces the fits of rainfall_scales.R", {
  ## shape parameters of the Weibull distribution (MLE, c = 0 and c = 1 with
  ## lambda = 0.5) and sigma of the lognormal distribution, in the same order,
  ## from the file rainfall_results.csv written by rainfall_scales.R
  ref <- list(
    list(s = "JAMMU & KASHMIR", m = "DEC",
         wei = c(0.985912, 1.232445, 0.883474), lno = c(1.527620, 0.843981, 2.198538)),
    list(s = "KONKAN & GOA", m = "DEC",
         wei = c(0.484463, 0.468490, 0.883148), lno = c(1.963628, 2.027404, 1.433339)),
    list(s = "NAGA MANI MIZO TRIPURA", m = "AUG",
         wei = c(2.417751, 5.740497, 5.944291), lno = c(0.271517, 0.195427, 0.196803)))
  d <- subset(rainfall, YEAR >= 1951 & YEAR <= 2014)
  settings <- list(c(0, 0), c(0.5, 0), c(0.5, 1))
  tol <- c(1e-3, 1e-3, 2e-3)
  for (r in ref) {
    x <- d[d$SUBDIVISION == r$s, r$m]
    x <- data.frame(x = x[!is.na(x) & x > 0])
    for (j in 1:3) {
      sh <- function(fam) mdpde(x ~ 1, data = x, family = fam, lambda = settings[[j]][1],
                                scale = settings[[j]][2])$shape
      expect_equal(sh("weibull"), r$wei[j], tolerance = tol[j])
      ## for the lognormal family the shape parameter is 1 / sigma
      expect_equal(1 / sh("lognormal"), r$lno[j], tolerance = tol[j])
    }
  }
})
