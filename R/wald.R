## Wald-type tests based on the minimum DPD estimators.

.htest <- function(W, df, method, object) {
  structure(list(statistic = c(W = W), parameter = c(df = df),
                 p.value = pchisq(W, df, lower.tail = FALSE), method = method,
                 data.name = if (is.null(object$call)) "mdpde_fit" else
                   paste(deparse(object$call), collapse = " ")),
            class = "htest")
}

## Linear hypothesis L theta = rhs, theta = (gamma, beta). With L = NULL the
## hypothesis is that all the slopes are zero. L can have as many columns
## as regression coefficients, and then it does not involve the shape.
wald_test <- function(object, L = NULL, rhs = 0) {
  if (!inherits(object, "mdpde")) stop("'object' must be a fit of mdpde()")
  th <- coef(object); V <- vcov(object); p <- length(th) - 1
  if (is.null(L)) {
    if (p < 2) stop("the model has no slopes")
    L <- cbind(0, diag(p - 1), 0)
  }
  if (!is.matrix(L)) L <- matrix(L, nrow = 1)
  if (ncol(L) == p) L <- cbind(L, 0)
  if (ncol(L) != p + 1)
    stop("'L' must have as many columns as regression coefficients, or one more for the shape parameter")
  if (anyNA(V)) stop("the variance-covariance matrix is not available")
  d <- drop(L %*% th) - rhs
  W <- drop(crossprod(d, solve(L %*% V %*% t(L), d)))
  .htest(W, nrow(L), "Wald-type test of a linear hypothesis, minimum DPD estimator", object)
}

## Hypothesis shape = beta0. For beta0 = 1 and the Weibull family it is the
## test of the exponential distribution.
wald_shape <- function(object, beta0 = 1) {
  if (!inherits(object, "mdpde")) stop("'object' must be a fit of mdpde()")
  if (!is.numeric(beta0) || length(beta0) != 1 || beta0 <= 0)
    stop("'beta0' must be a positive number")
  v <- object$vcov["shape", "shape"]
  if (is.na(v)) stop("the variance-covariance matrix is not available")
  .htest((object$shape - beta0)^2 / v, 1,
         paste0("Wald-type test of shape = ", format(beta0), ", minimum DPD estimator"), object)
}
