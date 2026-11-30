## Minimum DPD estimators of the log-location-scale regression model
##   log X_i = x_i' gamma + eps_i / beta,  eps_i with density g,
## in the scale c of the response (c = 0 logarithmic, c = 1 original).
##
## Internally the explanatory variables are centred, V, and the parameter is
## th = c(delta, g0, beta), with delta the slopes and g0 the intercept for
## the centred variables.

## Linear predictor of the centred variables, also when there are none
.lin <- function(V, d) if (ncol(V) > 0) drop(V %*% d) else numeric(nrow(V))

## Robust initial estimator. One explanatory variable: Theil-Sen slope.
## Several: least squares fit to the medians of the groups of equal rows.
## Intercept and shape: median and MAD of the residuals equated to the ones
## of the density g.
.robust_start <- function(V, y, f) {
  k <- ncol(V); n <- length(y)
  if (k == 0) {
    delta <- numeric(0)
  } else if (k == 1 && n <= 2000) {
    ij <- which(upper.tri(matrix(FALSE, n, n)), arr.ind = TRUE)
    v <- V[, 1]
    dv <- v[ij[, 2]] - v[ij[, 1]]
    delta <- median(((y[ij[, 2]] - y[ij[, 1]]) / dv)[dv != 0])
  } else {
    key <- apply(V, 1, paste, collapse = " ")
    med <- ave(y, key, FUN = median)
    delta <- unname(lm.fit(cbind(1, V), med)$coefficients[-1])
  }
  res <- y - .lin(V, delta)
  sigma <- mad(res, constant = 1) / f$mad
  if (!is.finite(sigma) || sigma <= 0) sigma <- sd(res)
  if (!is.finite(sigma) || sigma <= 0) sigma <- 1
  c(delta, median(res) - sigma * f$med, 1 / sigma)
}

## Scoring algorithm on the logarithmic scale, expression (eq-scoring) of
## the article. cst are the constants of dpd_constants() with ratio = 0.
.scoring <- function(th, V, y, lambda, f, cst, tol, maxit) {
  k <- ncol(V)
  VtV <- if (k > 0) crossprod(V) else NULL
  for (m in seq_len(maxit)) {
    beta <- th[k + 2]
    z <- beta * (y - th[k + 1] - .lin(V, th[seq_len(k)]))
    q <- exp(lambda * f$logg(z))
    psi <- f$psi(z)
    w1 <- psi * q
    w2 <- (1 - z * psi) * q
    d1 <- if (k > 0) drop(solve(VtV, crossprod(V, w1))) / (beta * cst$A[1, 1]) else numeric(0)
    d2 <- c(1 / beta, beta) * drop(solve(cst$A, c(mean(w1) - cst$a[1], mean(w2) - cst$a[2])))
    if (any(!is.finite(c(d1, d2)))) return(list(par = th, iter = m, conv = FALSE))
    h <- 1
    while (beta + h * d2[2] <= 0) h <- h / 2          # beta must remain positive
    new <- th + h * c(d1, d2)
    if (max(abs(new - th)) < tol) return(list(par = unname(new), iter = m, conv = TRUE))
    th <- new
  }
  list(par = unname(th), iter = maxit, conv = FALSE)
}

## Objective function in the scale c. par = c(delta, g0, log(beta)).
## For lambda = 0 it is minus the mean log-likelihood of the logarithms.
.objective <- function(par, V, y, lambda, scale, fam) {
  f <- .families[[fam]]; k <- ncol(V)
  mu <- par[k + 1] + .lin(V, par[seq_len(k)])
  lb <- par[k + 2]; beta <- exp(lb)
  lg <- f$logg(beta * (y - mu))
  if (lambda == 0) {
    val <- -mean(lb + lg)
  } else {
    logM <- .logM(fam, lambda, scale * lambda / beta)
    if (is.na(logM)) return(1e10)
    val <- mean(exp(lambda * lb - scale * lambda * mu + logM) -
                  (1 + 1 / lambda) * exp(lambda * (lb + lg) - scale * lambda * y))
  }
  if (is.finite(val)) val else 1e10
}

## Minimization of the objective function. The MLE starts from least
## squares. The minimum DPD estimators start from the MLE, from the robust
## initial estimator and from least squares, and the solution with the
## smallest objective function is kept. With refine = TRUE each run is
## BFGS, then Nelder-Mead and BFGS again with a small tolerance, because
## the objective function can be very flat in the regression coefficients.
.minimize <- function(V, y, lambda, scale, fam, refine) {
  f <- .families[[fam]]; k <- ncol(V)
  run <- function(s, lam, sc) {
    fn <- function(par) .objective(par, V, y, lam, sc, fam)
    op <- function(s, method, maxit, reltol)
      optim(s, fn, method = method, control = list(maxit = maxit, reltol = reltol))
    o <- try(if (refine)
      op(op(op(s, "BFGS", 1000, 1e-15)$par, "Nelder-Mead", 20000, 1e-15)$par,
         "BFGS", 2000, 1e-15) else op(s, "BFGS", 1000, 1e-12), silent = TRUE)
    if (inherits(o, "try-error") || !is.finite(o$value) || o$value >= 1e10) NULL else o
  }
  ls <- lm.fit(cbind(V, rep(1, length(y))), y)
  s0 <- sd(ls$residuals)
  if (!is.finite(s0) || s0 <= 0) s0 <- 1
  s.ls <- c(unname(ls$coefficients), -log(s0))
  if (lambda == 0) {
    cand <- list(run(s.ls, 0, 0))
  } else {
    ml <- run(s.ls, 0, 0)
    rs <- .robust_start(V, y, f)
    cand <- list(if (!is.null(ml)) run(ml$par, lambda, scale) else NULL,
                 run(c(rs[seq_len(k + 1)], log(rs[k + 2])), lambda, scale),
                 run(s.ls, lambda, scale))
  }
  cand <- cand[!vapply(cand, is.null, logical(1))]
  if (length(cand) == 0) stop("the minimization of the objective function failed")
  o <- cand[[which.min(vapply(cand, function(o) o$value, numeric(1)))]]
  list(par = c(unname(o$par[seq_len(k + 1)]), exp(unname(o$par[k + 2]))),
       conv = o$convergence == 0)
}

## Estimated variance-covariance matrix of (gamma, beta), from the matrices
## of each observation, expression (eq-struct) of the article. The weights
## are divided by a common factor, which cancels.
.vcov_mdpde <- function(X, gam, beta, fam, lambda, scale) {
  p <- ncol(X)
  V <- matrix(NA_real_, p + 1, p + 1)
  dimnames(V) <- list(c(colnames(X), "shape"), c(colnames(X), "shape"))
  cst <- dpd_constants(fam, lambda, scale / beta)
  if (!cst$exists) return(V)
  mu <- drop(X %*% gam)
  w <- exp(-scale * lambda * (mu - mean(mu)))
  blk <- function(M, w) {
    TL <- beta^2 * M[1, 1] * crossprod(X * sqrt(w))
    TR <- M[1, 2] * colSums(X * w)
    BR <- M[2, 2] * sum(w) / beta^2
    rbind(cbind(TL, TR), c(TR, BR))
  }
  J <- blk(cst$A, w)
  K <- blk(cst$A2 - tcrossprod(cst$a), w^2)
  Ji <- try(solve(J), silent = TRUE)
  if (inherits(Ji, "try-error")) return(V)
  S <- Ji %*% K %*% Ji
  V[] <- (S + t(S)) / 2
  V
}

mdpde_fit <- function(X, y, family = "weibull", lambda = 0.5, scale = 0,
                      method = c("auto", "scoring", "optim"), control = list()) {
  fam <- .family_name(family); f <- .families[[fam]]
  method <- match.arg(method)
  ctrl <- list(tol = 1e-10, maxit = 1000, refine = TRUE)
  ctrl[names(control)] <- control
  X <- as.matrix(X); y <- as.numeric(y)
  n <- length(y); p <- ncol(X)
  if (nrow(X) != n) stop("'X' and 'y' have different numbers of observations")
  if (any(!is.finite(X)) || any(!is.finite(y)))
    stop("missing or infinite values are not allowed")
  if (!is.numeric(lambda) || length(lambda) != 1 || !is.finite(lambda) || lambda < 0)
    stop("'lambda' must be a non-negative number")
  if (!is.numeric(scale) || length(scale) != 1 || !is.finite(scale))
    stop("'scale' must be a number")
  if (p < 1 || any(X[, 1] != 1))
    stop("the first column of the model matrix must be the intercept")
  if (qr(X)$rank < p) stop("the model matrix is not of full rank")
  if (n < p + 2) stop("too few observations")
  if (is.null(colnames(X)))
    colnames(X) <- c("(Intercept)", if (p > 1) paste0("x", seq_len(p - 1)))
  if (method == "scoring" && scale != 0)
    stop("the scoring algorithm is only available on the logarithmic scale, scale = 0")

  k <- p - 1
  xbar <- colMeans(X[, -1, drop = FALSE])
  V <- if (k > 0) sweep(X[, -1, drop = FALSE], 2, xbar) else matrix(0, n, 0)
  m <- median(y); y0 <- y - m

  use.scoring <- method == "scoring" || (method == "auto" && scale == 0 && lambda > 0)
  th <- NULL; iter <- NA_integer_; conv <- FALSE; used <- "optim"
  if (use.scoring) {
    cst <- dpd_constants(fam, lambda, 0)
    sc <- .scoring(.robust_start(V, y0, f), V, y0, lambda, f, cst, ctrl$tol, ctrl$maxit)
    if (sc$conv || method == "scoring") {
      th <- sc$par; iter <- sc$iter; conv <- sc$conv; used <- "scoring"
      if (!conv) warning("the scoring algorithm did not converge")
    } else {
      warning("the scoring algorithm did not converge, and the objective function has been minimized instead")
    }
  }
  if (is.null(th)) {
    o <- .minimize(V, y0, lambda, scale, fam, isTRUE(ctrl$refine))
    th <- o$par; conv <- o$conv
  }

  delta <- th[seq_len(k)]; beta <- th[k + 2]
  gam <- c(th[k + 1] + m - sum(xbar * delta), delta)
  names(gam) <- colnames(X)
  lp <- drop(X %*% gam)
  z <- beta * (y - lp)
  lw <- lambda * f$logg(z) - scale * lambda * y
  w <- exp(lw - max(lw))
  vc <- .vcov_mdpde(X, gam, beta, fam, lambda, scale)
  if (anyNA(vc))
    warning("the asymptotic variance-covariance matrix does not exist or could not be computed for these estimates")
  structure(list(coefficients = gam, shape = beta, vcov = vc, family = fam,
                 lambda = lambda, scale = scale, n = n,
                 linear.predictors = lp, residuals = z, weights = w,
                 objective = .objective(c(delta, th[k + 1] + m, log(beta)), V, y,
                                        lambda, scale, fam),
                 method = used, iterations = iter, converged = conv,
                 x = X, y = y), class = "mdpde")
}

mdpde <- function(formula, data, family = c("weibull", "lognormal", "loglogistic"),
                  lambda = 0.5, scale = 0, method = c("auto", "scoring", "optim"),
                  control = list()) {
  cl <- match.call()
  fam <- .family_name(family)
  method <- match.arg(method)
  mf <- match.call(expand.dots = FALSE)
  mf <- mf[c(1L, match(c("formula", "data"), names(mf), 0L))]
  mf$na.action <- quote(stats::na.omit)
  mf[[1L]] <- quote(stats::model.frame)
  mf <- eval(mf, parent.frame())
  mt <- attr(mf, "terms")
  x <- model.response(mf)
  if (is.null(x) || !is.numeric(x) || is.matrix(x))
    stop("the response must be a numeric vector")
  if (any(x <= 0)) stop("the response must be positive")
  if (attr(mt, "intercept") != 1) stop("the model must contain the intercept")
  X <- model.matrix(mt, mf)
  fit <- mdpde_fit(X, log(x), fam, lambda, scale, method, control)
  fit$call <- cl
  fit$terms <- mt
  fit$xlevels <- .getXlevels(mt, mf)
  fit
}

coef.mdpde <- function(object, ...) c(object$coefficients, shape = object$shape)

vcov.mdpde <- function(object, ...) object$vcov

nobs.mdpde <- function(object, ...) object$n

residuals.mdpde <- function(object, ...) object$residuals

weights.mdpde <- function(object, ...) object$weights

.scale_label <- function(scale)
  if (scale == 0) "logarithmic scale (c = 0)" else if (scale == 1) "original scale (c = 1)" else
    paste0("power scale c = ", format(scale))

print.mdpde <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  cat("\nMinimum DPD estimator, ", x$family, " regression model\n", sep = "")
  cat("lambda = ", format(x$lambda), ", ", .scale_label(x$scale), ", n = ", x$n, "\n", sep = "")
  if (!is.null(x$call)) cat("Call: ", paste(deparse(x$call), collapse = " "), "\n", sep = "")
  cat("\nRegression coefficients (location of the logarithm of the response):\n")
  print(format(x$coefficients, digits = digits), quote = FALSE)
  cat("\nShape parameter: ", format(x$shape, digits = digits), "\n\n", sep = "")
  invisible(x)
}

summary.mdpde <- function(object, ...) {
  est <- coef(object)
  se <- sqrt(diag(object$vcov))
  zval <- est / se
  tab <- cbind(Estimate = est, "Std. Error" = se, "z value" = zval,
               "Pr(>|z|)" = 2 * pnorm(-abs(zval)))
  ## for the shape parameter the hypothesis of interest is not shape = 0
  tab["shape", c("z value", "Pr(>|z|)")] <- NA
  structure(list(call = object$call, family = object$family, lambda = object$lambda,
                 scale = object$scale, n = object$n, coefficients = tab,
                 method = object$method, iterations = object$iterations,
                 converged = object$converged, objective = object$objective),
            class = "summary.mdpde")
}

print.summary.mdpde <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  cat("\nMinimum DPD estimator, ", x$family, " regression model\n", sep = "")
  cat("lambda = ", format(x$lambda), ", ", .scale_label(x$scale), ", n = ", x$n, "\n", sep = "")
  if (!is.null(x$call)) cat("Call: ", paste(deparse(x$call), collapse = " "), "\n", sep = "")
  cat("\n")
  printCoefmat(x$coefficients, digits = digits, na.print = "")
  cat("\nComputed by ", if (x$method == "scoring")
    paste0("the scoring algorithm, ", x$iterations, " iterations") else
      "minimization of the objective function",
    if (!x$converged) " (convergence not reached)" else "", "\n\n", sep = "")
  invisible(x)
}

predict.mdpde <- function(object, newdata = NULL, type = c("link", "quantile"),
                          p = 0.5, ...) {
  type <- match.arg(type)
  if (is.null(newdata)) {
    lp <- object$linear.predictors
  } else {
    if (is.null(object$terms))
      stop("'newdata' can only be used with models fitted by mdpde()")
    tt <- delete.response(object$terms)
    mf <- model.frame(tt, newdata, xlev = object$xlevels)
    lp <- drop(model.matrix(tt, mf) %*% object$coefficients)
  }
  if (type == "link") return(lp)
  if (!is.numeric(p) || length(p) != 1 || p <= 0 || p >= 1)
    stop("'p' must be a number between 0 and 1")
  exp(lp + .families[[object$family]]$qf(p) / object$shape)
}
