## Logistic pliable lasso (PL) and logistic group pliable lasso (GPL / svReg).
##
## The interface follows the SGPL package (SGPL_fit, SGPL_CV, SGPL_predict):
##   * same arguments: X, Z, y, lambda, alpha, groups_x, groups_z;
##   * Theta is K x p, as in SGPL_fit, so SGPL_predict() works on these fits;
##   * the CV error is the binomial deviance, as in SGPL_CV(family = "binomial");
##   * X and Z are NOT standardized internally, as in SGPL. Standardize first.
##
## zlinear = TRUE (default) includes the unpenalized modifier main effects theta0,
## as in SGPL. zlinear = FALSE fixes theta0 = 0 (the option also exists in svreg
## and pliable, but not in SGPL, so use it only when SGPL is fitted the same way).
##
## groups_x and groups_z are group labels. Columns of a group need not be
## adjacent (svreg::svReg() takes group sizes and assumes adjacent columns).
##
## Requires Rcpp and RcppArmadillo, with pl_gpl_logit.cpp in the working directory.

Rcpp::sourceCpp("pl_gpl_logit.cpp")

.check_logit <- function(X, Z, y, alpha, groups_x, groups_z) {
  if (!is.matrix(X) || !is.numeric(X) || !is.matrix(Z) || !is.numeric(Z))
    stop("X and Z must be numeric matrices.")
  if (nrow(Z) != nrow(X) || length(y) != nrow(X))
    stop("X, Z and y must have the same number of observations.")
  if (!all(is.finite(X)) || !all(is.finite(Z))) stop("X and Z must be finite.")
  if (!all(y %in% c(0, 1)) || length(unique(y)) < 2L)
    stop("y must contain both 0s and 1s, and nothing else.")
  if (length(alpha) != 1L || is.na(alpha) || alpha < 0 || alpha >= 1)
    stop("alpha must lie in [0, 1).")   # alpha = 1 leaves beta unpenalized in PL/GPL
  if (length(groups_x) != ncol(X) || anyNA(groups_x)) stop("groups_x must have one label per column of X.")
  if (length(groups_z) != ncol(Z) || anyNA(groups_z)) stop("groups_z must have one label per column of Z.")
}

.labels <- function(g, m) if (is.null(g)) seq_len(m) else match(g, unique(g))

## Smallest lambda with (beta, Theta) = 0, for the logistic loss
pl_gpl_lambda_max <- function(X, Z, y, method = c("PL", "GPL"), alpha = 0.5,
                              groups_x = NULL, groups_z = NULL, zlinear = TRUE) {
  method <- match.arg(method)
  gx <- .labels(groups_x, ncol(X)); gz <- .labels(groups_z, ncol(Z))
  .check_logit(X, Z, y, alpha, gx, gz)
  null <- suppressWarnings(stats::glm.fit(if (zlinear) cbind(1, Z) else matrix(1, length(y), 1), y, family = stats::binomial(),
            control = stats::glm.control(epsilon = 1e-12, maxit = 100)))
  mu <- null$fitted.values
  if (!null$converged || min(mu) < 1e-7 || max(mu) > 1 - 1e-7)
    warning("The null model y ~ Z did not converge or is (nearly) separated; ",
            "its unpenalized coefficients may not be finite.")
  pl_gpl_lambda_max_cpp(X, Z, y - mu, alpha, method == "GPL", gx, gz)
}

## Fit a whole lambda path (warm starts)
pl_gpl_logit_path <- function(X, Z, y, method = c("PL", "GPL"), lambda_seq = NULL,
                              alpha = 0.5, groups_x = NULL, groups_z = NULL,
                              nlambda = 25L, lambda_ratio = 0.005,
                              tol = 1e-6, max_iter = 50000L, zlinear = TRUE) {
  method <- match.arg(method)
  gx <- .labels(groups_x, ncol(X)); gz <- .labels(groups_z, ncol(Z))
  .check_logit(X, Z, y, alpha, gx, gz)
  if (is.null(lambda_seq)) {
    lmax <- pl_gpl_lambda_max(X, Z, y, method, alpha, gx, gz, zlinear)
    lambda_seq <- exp(seq(log(lmax), log(lambda_ratio * lmax), length.out = nlambda))
  }
  if (!is.numeric(lambda_seq) || anyNA(lambda_seq) || any(lambda_seq < 0))
    stop("lambda_seq must contain non-negative numbers.")
  lambda_seq <- sort(lambda_seq, decreasing = TRUE)
  fit <- pl_gpl_logit_path_cpp(X, Z, as.numeric(y), lambda_seq, alpha, method == "GPL",
                               gx, gz, tol, max_iter, zlinear)
  for (nm in c("lambda_seq", "beta0", "objective", "loss", "pg_residual", "n_iter"))
    fit[[nm]] <- as.numeric(fit[[nm]])
  if (!all(fit$converged))
    warning(method, ": ", sum(!fit$converged), " lambda value(s) did not reach tol; increase max_iter.")
  dimnames(fit$beta) <- list(colnames(X), NULL)
  dimnames(fit$theta0) <- list(colnames(Z), NULL)
  dimnames(fit$Theta) <- list(colnames(Z), colnames(X), NULL)
  fit$method <- method; fit$alpha <- alpha
  fit
}

.fit_one <- function(method, X, Z, y, lambda, alpha, groups_x, groups_z, tol, max_iter, zlinear) {
  if (length(lambda) != 1L) stop("lambda must be a single number.")
  f <- pl_gpl_logit_path(X, Z, y, method, lambda, alpha, groups_x, groups_z,
                         tol = tol, max_iter = max_iter, zlinear = zlinear)
  list(beta = f$beta[, 1], Theta = matrix(f$Theta[, , 1], ncol(Z), ncol(X),
                                          dimnames = list(colnames(Z), colnames(X))),
       beta0 = f$beta0, theta0 = f$theta0[, 1], lambda = lambda, alpha = alpha,
       objective = f$objective, loss = f$loss, pg_residual = f$pg_residual,
       converged = f$converged, n_iter = f$n_iter, method = method, family = "binomial")
}

## ---- Logistic PL ----------------------------------------------------------
PL_logit_fit <- function(X, Z, y, lambda, alpha = 0.5, tol = 1e-7, max_iter = 200000L, zlinear = TRUE)
  .fit_one("PL", X, Z, y, lambda, alpha, NULL, NULL, tol, max_iter, zlinear)

## ---- Logistic GPL (svReg) ---------------------------------------------------
GPL_logit_fit <- function(X, Z, y, lambda, alpha = 0.5, groups_x = NULL, groups_z = NULL,
                          tol = 1e-7, max_iter = 200000L, zlinear = TRUE)
  .fit_one("GPL", X, Z, y, lambda, alpha, groups_x, groups_z, tol, max_iter, zlinear)

## ---- Prediction: type = "link" (log-odds) or "response" (probability) -------
logit_predict <- function(fit, X, Z, type = c("link", "response")) {
  type <- match.arg(type)
  eta <- as.numeric(fit$beta0 + Z %*% fit$theta0 + X %*% fit$beta + rowSums(X * (Z %*% fit$Theta)))
  if (type == "link") eta else stats::plogis(eta)
}

## 2 * mean log-loss, as in SGPL_CV(family = "binomial")
binomial_deviance <- function(y, eta)
  2 * mean(pmax(eta, 0) - y * eta + log1p(exp(-abs(eta))))

## ---- Cross-validation -------------------------------------------------------
## Pass foldid = SGPL_CV(...)$foldid so that all methods use the same folds.
pl_gpl_logit_CV <- function(X, Z, y, method = c("PL", "GPL"), lambda_seq = NULL, alpha = 0.5,
                            groups_x = NULL, groups_z = NULL, nfolds = 5L, foldid = NULL,
                            tol = 1e-6, max_iter = 50000L, zlinear = TRUE) {
  method <- match.arg(method)
  n <- nrow(X)
  if (is.null(foldid)) {                       # stratified by class, as in SGPL_CV
    foldid <- integer(n)
    for (cl in 0:1) {
      id <- which(y == cl)
      foldid[id] <- sample(rep(seq_len(nfolds), length.out = length(id)))
    }
  }
  if (length(foldid) != n || anyNA(foldid)) stop("foldid must have one label per observation.")
  folds <- sort(unique(foldid)); nfolds <- length(folds)
  if (nfolds < 2L) stop("At least two folds are required.")

  full <- pl_gpl_logit_path(X, Z, y, method, lambda_seq, alpha, groups_x, groups_z,
                            tol = tol, max_iter = max_iter, zlinear = zlinear)
  lam <- full$lambda_seq; nL <- length(lam)
  cv_err <- matrix(NA_real_, nfolds, nL)
  for (f in seq_len(nfolds)) {
    te <- foldid == folds[f]; tr <- !te
    fit <- pl_gpl_logit_path(X[tr, , drop = FALSE], Z[tr, , drop = FALSE], y[tr], method, lam,
                             alpha, groups_x, groups_z, tol = tol, max_iter = max_iter, zlinear = zlinear)
    for (li in seq_len(nL)) {
      one <- list(beta = fit$beta[, li], Theta = matrix(fit$Theta[, , li], ncol(Z), ncol(X)),
                  beta0 = fit$beta0[li], theta0 = fit$theta0[, li])
      cv_err[f, li] <- binomial_deviance(y[te],
        logit_predict(one, X[te, , drop = FALSE], Z[te, , drop = FALSE]))
    }
  }
  cv_mean <- colMeans(cv_err); cv_se <- apply(cv_err, 2, stats::sd) / sqrt(nfolds)
  best <- which.min(cv_mean); i1 <- which(cv_mean <= cv_mean[best] + cv_se[best])[1]
  list(lambda_seq = lam, cv_mean = cv_mean, cv_se = cv_se, lambda_min = lam[best],
       lambda_1se = lam[i1], best_idx = best, idx_1se = i1, cv_error = cv_err,
       foldid = foldid, path = full, method = method, family = "binomial")
}

PL_logit_CV  <- function(X, Z, y, ...) pl_gpl_logit_CV(X, Z, y, method = "PL", ...)
GPL_logit_CV <- function(X, Z, y, ...) pl_gpl_logit_CV(X, Z, y, method = "GPL", ...)
