## Compile once per R session. Install Rcpp and RcppArmadillo first.
Rcpp::sourceCpp("svreg_fast.cpp", rebuild = FALSE, showOutput = FALSE)

predict_svreg_path <- function(fit, X, Z) {
  X <- as.matrix(X); Z <- as.matrix(Z)
  L <- length(fit$lambda_seq)
  out <- matrix(rep(fit$beta0_raw_vec, each = nrow(X)), nrow(X), L)
  out <- out + Z %*% fit$theta0_raw_vec + X %*% fit$beta_raw_mat
  theta <- fit$theta_raw_mat
  if (L == 1L && length(dim(theta)) == 2L) {
    theta <- array(theta, c(ncol(X), ncol(Z), 1L))
  }
  for (j in seq_len(ncol(X))) {
    out <- out + (X[, j] * Z) %*% theta[j, , , drop = FALSE][1, , ]
  }
  out
}

cv_fast_common <- function(X, Z, Y, lambda_seq, foldid, fit_fun) {
  X <- as.matrix(X); Z <- as.matrix(Z); Y <- as.numeric(Y)
  foldid <- as.integer(foldid)
  kfold <- max(foldid)
  stopifnot(length(foldid) == nrow(X), identical(sort(unique(foldid)), seq_len(kfold)))

  full_fit <- fit_fun(X, Z, Y, lambda_seq)
  lambda_seq <- full_fit$lambda_seq
  sqerror <- matrix(NA_real_, nrow(X), length(lambda_seq))
  cvfold <- matrix(NA_real_, kfold, length(lambda_seq))
  n_iter_folds <- matrix(NA_integer_, kfold, length(lambda_seq))
  for (fold in seq_len(kfold)) {
    message("CV fold ", fold, " / ", kfold)
    tr <- foldid != fold; te <- !tr
    fit <- fit_fun(X[tr, , drop = FALSE], Z[tr, , drop = FALSE], Y[tr], lambda_seq)
    n_iter_folds[fold, ] <- as.integer(fit$n_iter)
    pred <- predict_svreg_path(fit, X[te, , drop = FALSE], Z[te, , drop = FALSE])
    loss <- (Y[te] - pred)^2
    sqerror[te, ] <- loss
    cvfold[fold, ] <- colMeans(loss)
  }
  cvm <- colMeans(sqerror)
  cvse <- apply(cvfold, 2L, sd) / sqrt(kfold)
  imin <- which.min(cvm)
  eligible <- which(cvm <= cvm[imin] + cvse[imin])
  i1se <- eligible[which.max(lambda_seq[eligible])]
  c(full_fit, list(lambda_min = lambda_seq[imin], lambda_1se = lambda_seq[i1se],
                   cvm = cvm, cvse = cvse, cvfold = cvfold,
                   sqerror = sqerror, foldid = foldid,
                   n_iter_folds = n_iter_folds))
}

cv_plasso_cpp <- function(X, Z, Y, lambda_seq, foldid, alpha = .5,
                          tt = .1, zlinear = TRUE, tol = 1e-7, iter = 500L) {
  cv_fast_common(X, Z, Y, lambda_seq, foldid,
    function(x, z, y, lam) plasso_cpp(x, z, y, lam, alpha, tt, zlinear, tol, iter))
}

cv_svReg_cpp <- function(X, Z, Y, df_X, df_Z, lambda_seq, foldid,
                         alpha = .5, tt = .1, zlinear = TRUE,
                         tol = 1e-7, iter = 500L) {
  cv_fast_common(X, Z, Y, lambda_seq, foldid,
    function(x, z, y, lam) svReg_cpp(x, z, y, df_X, df_Z, lam,
                                     alpha, tt, zlinear, tol, iter))
}
