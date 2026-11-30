## The expected values are the ones of the article (Martin, 2026), obtained
## there with the scripts of the folder paper-scripts of the repository.
near <- function(a, b, eps) expect_lt(max(abs(unname(a) - b)), eps)
se <- function(fit) unname(sqrt(diag(vcov(fit))))

test_that("the data sets have the sizes of the article", {
  expect_equal(dim(fluid), c(76L, 2L))
  expect_equal(dim(tungsten), c(60L, 2L))
  expect_equal(nrow(mice), 38L)
  expect_equal(sum(jkrain$rainfall > 0), 62L)
})

test_that("insulating fluid, logarithmic scale", {
  f <- mdpde(time ~ log(voltage), data = fluid, family = "weibull", lambda = 0.2)
  expect_true(f$converged)
  expect_identical(f$method, "scoring")
  near(coef(f)[2:3], c(-18.2343, 0.7645), 2e-4)
  near(se(f)[2:3], c(1.5891, 0.0713), 2e-4)
  near(wald_shape(f, 1)$statistic, 10.918, 5e-3)
  near(predict(f, data.frame(voltage = 20), type = "quantile") / 96656, 1, 1e-4)

  f <- mdpde(time ~ log(voltage), data = fluid, family = "weibull", lambda = 0.5)
  near(coef(f)[2:3], c(-18.8504, 0.7649), 2e-4)
  near(se(f)[2:3], c(1.7064, 0.0796), 2e-4)
  near(wald_shape(f, 1)$statistic, 8.724, 5e-3)
  ## standard error of the slope from the constant kappa_g
  v <- log(fluid$voltage)
  near(se(f)[2], sqrt(kappa_g("weibull", 0.5) / (f$shape^2 * sum((v - mean(v))^2))), 1e-6)
  ## the scoring algorithm and the minimization give the same estimates
  g <- mdpde(time ~ log(voltage), data = fluid, family = "weibull", lambda = 0.5,
             method = "optim")
  near(coef(f), coef(g), 1e-4)
})

test_that("insulating fluid, maximum likelihood", {
  f <- mdpde(time ~ log(voltage), data = fluid, family = "weibull", lambda = 0)
  near(coef(f)[2:3], c(-17.730, 0.777), 1e-3)
  near(se(f)[2:3], c(1.529, 0.069), 1e-3)
  near(wald_shape(f, 1)$statistic, 10.350, 2e-2)
})

test_that("insulating fluid, original scale", {
  f <- mdpde(time ~ log(voltage), data = fluid, family = "weibull", lambda = 0.5, scale = 1)
  near(coef(f)[2:3], c(-17.502, 1.022), 5e-3)
  near(se(f)[2:3], c(2.008, 0.134), 5e-3)
  f <- mdpde(time ~ log(voltage), data = fluid, family = "weibull", lambda = 0.2, scale = 1)
  near(coef(f)[2:3], c(-18.097, 0.837), 5e-3)
})

test_that("fracture stress data", {
  f <- mdpde(stress ~ log(rate), data = tungsten, family = "weibull", lambda = 0)
  near(coef(f)[1], 7.8667, 1e-4)
  near(coef(f)[2], 0.021867, 5e-6)
  near(1 / f$shape, 0.10594, 2e-5)
  near(wald_test(f)$statistic, 27.10, 2e-2)
  f <- mdpde(stress ~ log(rate), data = tungsten, family = "weibull", lambda = 0.5)
  near(c(coef(f)[2] * 100, f$shape), c(2.021, 10.141), 2e-3)
  near(wald_test(f)$statistic, 22.11, 2e-2)
  near(wald_test(f)$statistic, wald_test(f, L = matrix(c(0, 1), 1))$statistic, 1e-10)
  f <- mdpde(stress ~ log(rate), data = tungsten, family = "weibull", lambda = 0.5, scale = 1)
  near(c(coef(f)[2] * 100, f$shape), c(2.024, 10.091), 3e-3)
})

test_that("single sample, rainfall of Jammu and Kashmir in December", {
  d <- subset(jkrain, rainfall > 0)
  sh <- function(lambda, scale)
    mdpde(rainfall ~ 1, data = d, family = "weibull", lambda = lambda, scale = scale)$shape
  near(c(sh(0, 0), sh(0.5, 1), sh(0.5, 0)), c(0.986, 0.883, 1.232), 2e-3)
})

test_that("equivariance on the logarithmic scale", {
  X <- cbind(1, log(fluid$voltage)); y <- log(fluid$time)
  f <- mdpde_fit(X, y, "weibull", 0.5)
  ## power transformation x -> a x^b
  a <- 3; b <- 2
  g <- mdpde_fit(X, log(a) + b * y, "weibull", 0.5)
  near(coef(g), c(log(a) + b * coef(f)[1], b * coef(f)[2], coef(f)[3] / b), 1e-6)
  near(wald_test(g)$statistic, wald_test(f)$statistic, 1e-5)
  ## regression equivariance
  u <- c(0.5, 2)
  g <- mdpde_fit(X, y + drop(X %*% u), "weibull", 0.5)
  near(coef(g), coef(f) + c(u, 0), 1e-6)
})

test_that("the three families and the methods run", {
  for (fam in c("weibull", "lognormal", "loglogistic")) {
    f <- mdpde(stress ~ log(rate), data = tungsten, family = fam, lambda = 0.2)
    expect_true(f$converged)
    expect_length(residuals(f), 60L)
    expect_equal(max(weights(f)), 1)
    expect_equal(nobs(f), 60L)
    expect_s3_class(summary(f), "summary.mdpde")
  }
  expect_error(mdpde(time ~ log(voltage) - 1, data = fluid), "intercept")
  expect_error(mdpde(time ~ log(voltage), data = fluid, scale = 1, method = "scoring"),
               "logarithmic scale")
})
