## The expected values are the ones of the article (Martin, 2026), obtained
## there with the scripts of the folder paper-scripts of the repository.
near <- function(a, b, eps) expect_lt(max(abs(a - b)), eps)

test_that("kappa_g gives the constants of the slopes", {
  near(kappa_g("weibull", c(0.2, 0.5)), c(1.04688, 1.20858), 1e-5)
  near(kappa_g("lognormal", c(0.2, 0.5)), c(1.04316, 1.19324), 1e-5)
  near(kappa_g("loglogistic", c(0.2, 0.5)), c(3.10135, 3.45843), 1e-5)
  ## closed form for the normal density
  l <- c(0.1, 0.3, 1)
  near(kappa_g("lognormal", l), (1 + l^2 / (1 + 2 * l))^(3 / 2), 1e-7)
  ## for lambda = 0, the reciprocal of the Fisher information of the location
  near(kappa_g("lognormal", 0), 1, 1e-7)
  near(kappa_g("loglogistic", 0), 3, 1e-7)
})

test_that("the first component of a_lambda is zero on the logarithmic scale", {
  for (fam in c("weibull", "lognormal", "loglogistic"))
    near(dpd_constants(fam, 0.5)$a[1], 0, 1e-7)
})

test_that("dpd_efficiency gives the ratios of asymptotic variances of the article", {
  e <- dpd_efficiency("weibull", 0.5)
  near(e[c("location", "shape", "correlation")], c(1.1893, 1.3533, 0.295), 6e-4)
  e <- dpd_efficiency("weibull", 0.5, ratio = 1 / 0.8)
  near(e[c("location", "shape", "correlation")], c(1.2674, 1.8885, -0.109), 6e-4)
  e <- dpd_efficiency("weibull", 0.5, ratio = 1 / 1.5)
  near(e[c("location", "shape", "correlation")], c(1.1532, 1.2769, 0.142), 6e-4)
  e <- dpd_efficiency("loglogistic", 0.5, ratio = 1 / 1.5)
  near(e[c("location", "shape")], c(1.1730, 1.4720), 6e-4)
  e <- dpd_efficiency("lognormal", 0.5, ratio = 1 / 0.8)
  near(e[c("location", "shape", "correlation")], c(1.2855, 1.6452, -0.239), 6e-4)
  ## closed form of the lognormal distribution on the logarithmic scale
  l <- 0.5
  e <- dpd_efficiency("lognormal", l)
  near(e["shape"], 2 * (1 + l)^5 / (l^2 + 2)^2 *
         ((4 * l^2 + 2) / (1 + 2 * l)^(5 / 2) - l^2 / (1 + l)^3), 1e-6)
  near(e["correlation"], 0, 1e-7)
})

test_that("the efficiency depends on the scale and the shape through their ratio", {
  ## scale c with shape beta and scale 2c with shape 2 beta
  ## the slope constant is only defined on the logarithmic scale (NA here)
  k <- c("location", "shape", "correlation")
  near(dpd_efficiency("weibull", 0.5, 1 / 5)[k], dpd_efficiency("weibull", 0.5, 2 / 10)[k], 1e-10)
})

test_that("the matrices do not exist beyond the condition of existence", {
  ## beta (1 + 2 lambda) > 2 c lambda fails for beta = 0.4, c = 1, lambda = 1
  expect_false(dpd_constants("weibull", 1, ratio = 1 / 0.4)$exists)
  expect_false(dpd_constants("loglogistic", 1, ratio = 1 / 0.4)$exists)
  expect_true(dpd_constants("lognormal", 1, ratio = 1 / 0.4)$exists)
})

test_that("influence_function gives the values of the article", {
  x <- c(1e-2, 1e-8)
  near(influence_function(x, "weibull", 0.8, 0.5, scale = 1),
       rbind(c(-1.27, -2.15), c(41.85, -56.94)), 6e-3)
  near(influence_function(x, "weibull", 0.8, 0.5, scale = 0),
       rbind(c(-1.13, -1.15), c(-0.15, -0.32)), 6e-3)
  near(influence_function(1e-2, "lognormal", 0.8, 0.5, scale = 1), c(1.42, -3.05), 6e-3)
  near(influence_function(1e-2, "lognormal", 0.8, 0.5, scale = 0), c(-0.28, -0.68), 6e-3)
})

test_that("if_bounded follows the proposition on the influence function", {
  expect_identical(if_bounded("weibull", c(0.8, 1, 1.5), scale = 1), c(FALSE, FALSE, TRUE))
  expect_identical(if_bounded("loglogistic", c(0.8, 1.5), scale = 0), c(TRUE, TRUE))
  expect_identical(if_bounded("lognormal", 0.5, scale = 1), TRUE)
})
