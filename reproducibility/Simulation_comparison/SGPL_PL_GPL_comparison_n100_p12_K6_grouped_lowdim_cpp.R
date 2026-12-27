## Paired SGPL / PL / GPL simulation comparison
## Grouped low-dimensional setting: n = 100, p = 12 (3 X groups of 4),
## K = 6 (2 Z groups of 3), so n > p(K + 1) = 84.
##
## Scenario design (same structure as the high-dimensional scenario):
##   * 2 of the 3 X groups are active; X group 3 is entirely inactive.
##   * Each active X group contains zero predictors (within-group sparsity):
##     x1, x2, x3 active and x4 zero in group 1; x5, x7 active and x6, x8 zero
##     in group 2.
##   * Signs are coherent within an active group and alternate between groups.
##   * Effect modification is group-structured: within an active X group,
##     the modified predictors all use the SAME Z group, and only 2 of its
##     3 modifiers (z3 and z6 are zero in every block). theta_j != 0 only if
##     beta_j != 0 (strong hierarchy in the truth).
##   * rho_x, rho_z, SNR, alpha and all tuning/solver settings are identical
##     to the high-dimensional scenario. PL and GPL estimate the unpenalised
##     linear Z terms (zlinear = TRUE), as SGPL does.
##
## This script performs ONLY the three-method comparison. Each replication
## uses the same generated training/test data and the same CV folds for all
## three methods. Completed datasets and fits are saved separately, allowing
## an interrupted run to resume when overwrite = FALSE.
##
## PL and GPL (svReg) are fitted with the compiled proximal-gradient solvers
## (svreg_fast.cpp via svreg_fast_wrappers.R), validated against the svreg
## package objective. CV for PL/GPL uses
## raw-scale coefficients on the raw validation fold and the shared foldid.

cpp_files <- c("svreg_fast.cpp", "svreg_fast_wrappers.R")
missing_cpp <- cpp_files[!file.exists(cpp_files)]
if (length(missing_cpp)) {
  stop("Place ", paste(missing_cpp, collapse = ", "),
       " in the working directory before running this script.")
}
source("svreg_fast_wrappers.R")   # compiles svreg_fast.cpp once per session

stopifnot(
  is.function(plasso_cpp),
  is.function(svReg_cpp),
  is.function(cv_plasso_cpp),
  is.function(cv_svReg_cpp),
  is.function(SGPL::SGPL_fit),
  is.function(SGPL::SGPL_CV),
  is.function(SGPL::SGPL_predict)
)

cfg <- list(
  n = 100L,
  p = 12L,
  K = 6L,
  x_group_size = 4L,              # three X groups
  z_group_size = 3L,              # two Z groups
  ## Truth: positions of the active predictors within each X group
  ## (integer(0) = inactive group) and, among them, how many are modified;
  ## modified predictors in X group g use Z group z_group_for_x[g], with
  ## z_active_per_group of its 3 modifiers.
  active_pos_within_group = list(c(1L, 2L, 3L), c(1L, 3L), integer(0)),
  n_modified_per_x_group = c(2L, 1L, 0L),           # 6 active theta
  z_group_for_x = c(1L, 2L, NA_integer_),
  z_active_per_group = 2L,
  n_rep = 50L,                     # 3L for a pilot; 50L for the paper
  n_test = 1000L,
  alpha = 0.80,                    # 0.80: Table 2 of the paper; 0.50: Table 6 (Supplement)
  nfolds = 5L,
  nlambda = 25L,
  lambda_min_ratio = 0.005,
  snr = 5,
  rho_x_within = 0.8,
  rho_z_within = 0.60,
  support_tol = 1e-4,
  master_seed = 20260929L,
  methods = c("SGPL", "PL", "GPL"),
  ## SGPL solver settings (used in both the CV fits and the final fit).
  sgpl_tol = 1e-7,
  sgpl_max_iter_out = 1000L,
  sgpl_max_iter_in = 100L,
  ## Compiled PL/GPL solver settings. tt only caps the step, which is
  ## min(tt, 0.99 / Lipschitz); it does not change the optimum.
  svreg_tol = 1e-12,              # FISTA solver; see svreg_fast.cpp
  svreg_iter = 20000L,
  svreg_tt = 0.1,
  ## Estimate the unpenalised linear Z terms (theta0) in PL and GPL, as SGPL
  ## does, so that all three methods fit the same model class.
  svreg_zlinear = TRUE,
  output_dir = "sgpl_pl_gpl_comparison_n100_p12_K6_grouped_lowdim_rho080_cpp",
  overwrite = FALSE,
  fail_fast = TRUE
)

n_active_per_x_group <- lengths(cfg$active_pos_within_group)
stopifnot(
  cfg$n > cfg$p * (cfg$K + 1L),                       # low-dimensional
  cfg$p %% cfg$x_group_size == 0L,
  cfg$K %% cfg$z_group_size == 0L,
  length(cfg$active_pos_within_group) == cfg$p / cfg$x_group_size,
  length(cfg$n_modified_per_x_group) == cfg$p / cfg$x_group_size,
  length(cfg$z_group_for_x) == cfg$p / cfg$x_group_size,
  all(unlist(cfg$active_pos_within_group) %in% seq_len(cfg$x_group_size)),
  !any(vapply(cfg$active_pos_within_group, anyDuplicated, 0L) > 0L),
  any(n_active_per_x_group == 0L),                    # an inactive group
  all(n_active_per_x_group < cfg$x_group_size),       # zeros in active groups
  all(cfg$n_modified_per_x_group <= n_active_per_x_group),
  cfg$z_active_per_group <= cfg$z_group_size,
  cfg$nfolds >= 3L,
  cfg$n_rep >= 1L
)

dir.create(cfg$output_dir, recursive = TRUE, showWarnings = FALSE)
for (d in c("datasets", "fits", "lambda_grids", "results")) {
  dir.create(file.path(cfg$output_dir, d), showWarnings = FALSE)
}
saveRDS(cfg, file.path(cfg$output_dir, sprintf("simulation_config_alpha%03d.rds", round(100 * cfg$alpha))))

`%||%` <- function(x, y) if (is.null(x)) y else x

## Result files carry the value of alpha, so runs at 0.8 and 0.5 are both kept.
alpha_tag <- sprintf("alpha%03d", round(100 * cfg$alpha))

grouped_normal <- function(n, groups, rho) {
  groups <- as.integer(groups)
  out <- matrix(NA_real_, n, length(groups))
  for (g in unique(groups)) {
    idx <- which(groups == g)
    latent <- rnorm(n)
    noise <- matrix(rnorm(n * length(idx)), n, length(idx))
    out[, idx] <- sqrt(rho) * latent + sqrt(1 - rho) * noise
  }
  out
}

standardize_train_test <- function(train, test) {
  center <- colMeans(train)
  scale_ <- apply(train, 2L, sd)
  scale_[!is.finite(scale_) | scale_ == 0] <- 1
  list(
    train = sweep(sweep(train, 2L, center, "-"), 2L, scale_, "/"),
    test = sweep(sweep(test, 2L, center, "-"), 2L, scale_, "/"),
    center = center,
    scale = scale_
  )
}

make_truth <- function(p, K, x_group_size, z_group_size) {
  groups_x <- rep(seq_len(p / x_group_size), each = x_group_size)
  groups_z <- rep(seq_len(K / z_group_size), each = z_group_size)
  n_gx <- p / x_group_size

  beta <- numeric(p)
  Theta <- matrix(0, nrow = K, ncol = p)
  ## Fixed, deterministic truth (identical across replications).
  signs <- c(1, -1, 1, -1, 1, -1)[seq_len(n_gx)]
  ## Coherent signs within a group (a shared group-level effect), alternating
  ## between groups. Mixed signs among positively correlated predictors
  ## would largely cancel and remove the group signal.
  beta_mag <- c(2.5, 2.0, 1.75, 1.5, 2.25, 1.25)     # within-group pattern
  theta_mag <- c(1.5, 1.2)                           # per modified predictor

  for (g in seq_len(n_gx)) {
    pos <- cfg$active_pos_within_group[[g]]
    n_act <- length(pos)
    if (n_act == 0L) next
    idx <- which(groups_x == g)
    active_j <- idx[pos]
    beta[active_j] <- signs[g] * beta_mag[seq_len(n_act)]

    n_mod <- cfg$n_modified_per_x_group[g]
    if (n_mod > 0L) {
      zk <- which(groups_z == cfg$z_group_for_x[g])[seq_len(cfg$z_active_per_group)]
      for (m in seq_len(n_mod)) {
        Theta[zk, active_j[m]] <- signs[g] * theta_mag * (1 - 0.1 * (m - 1))
      }
    }
  }

  list(
    beta = beta,
    Theta = Theta,
    groups_x = as.integer(groups_x),
    groups_z = as.integer(groups_z),
    active_groups = which(lengths(cfg$active_pos_within_group) > 0L)
  )
}

## Validate the simulation truth so that a later edit cannot silently
## change the intended design.
truth_check <- make_truth(cfg$p, cfg$K, cfg$x_group_size, cfg$z_group_size)
stopifnot(
  identical(as.integer(table(truth_check$groups_x)), rep(4L, 3L)),
  identical(as.integer(table(truth_check$groups_z)), rep(3L, 2L)),
  sum(truth_check$beta != 0) == 5L,
  sum(truth_check$Theta != 0) == 6L,
  identical(truth_check$active_groups, c(1L, 2L)),
  all(truth_check$beta[9:12] == 0),
  all(truth_check$Theta[, 9:12, drop = FALSE] == 0),
  all(truth_check$Theta[c(3, 6), , drop = FALSE] == 0),
  all(colSums(truth_check$Theta != 0) == 0 | truth_check$beta != 0)
)
rm(truth_check)

linear_predictor <- function(X, Z, beta, Theta, beta0 = 0, theta0 = NULL) {
  if (is.null(theta0)) theta0 <- numeric(ncol(Z))
  as.numeric(
    beta0 + Z %*% theta0 +
      rowSums(X * (matrix(beta, nrow(X), ncol(X), byrow = TRUE) +
                     Z %*% Theta))
  )
}

dataset_path <- function(rep_id) {
  file.path(
    cfg$output_dir, "datasets",
    sprintf("grouped_ld_p%04d_K%02d_n%04d_rep%02d.rds", cfg$p, cfg$K, cfg$n, rep_id)
  )
}

make_dataset <- function(rep_id) {
  set.seed(cfg$master_seed + rep_id)
  truth <- make_truth(cfg$p, cfg$K, cfg$x_group_size, cfg$z_group_size)

  X_train_raw <- grouped_normal(cfg$n, truth$groups_x, cfg$rho_x_within)
  X_test_raw <- grouped_normal(cfg$n_test, truth$groups_x, cfg$rho_x_within)
  Z_train_raw <- grouped_normal(cfg$n, truth$groups_z, cfg$rho_z_within)
  Z_test_raw <- grouped_normal(cfg$n_test, truth$groups_z, cfg$rho_z_within)

  xs <- standardize_train_test(X_train_raw, X_test_raw)
  zs <- standardize_train_test(Z_train_raw, Z_test_raw)
  mu_train <- linear_predictor(xs$train, zs$train, truth$beta, truth$Theta)
  mu_test <- linear_predictor(xs$test, zs$test, truth$beta, truth$Theta)
  sigma <- sd(mu_train) / cfg$snr

  list(
    id = sprintf("grouped_ld_p%04d_K%02d_n%04d_rep%02d", cfg$p, cfg$K, cfg$n, rep_id),
    regime = "grouped_low_dimensional_n_gt_pK",
    n = cfg$n, p = cfg$p, K = cfg$K, rep = rep_id,
    seed = cfg$master_seed + rep_id,
    X_train = unname(xs$train), Z_train = unname(zs$train),
    y_train = mu_train + rnorm(cfg$n, sd = sigma),
    X_test = unname(xs$test), Z_test = unname(zs$test),
    y_test = mu_test + rnorm(cfg$n_test, sd = sigma),
    mu_train = mu_train, mu_test = mu_test, sigma = sigma,
    beta_true = truth$beta, Theta_true = truth$Theta,
    groups_x = truth$groups_x, groups_z = truth$groups_z,
    active_groups = truth$active_groups,
    train_center = list(X = xs$center, Z = zs$center),
    train_scale = list(X = xs$scale, Z = zs$scale)
  )
}

get_dataset <- function(rep_id) {
  path <- dataset_path(rep_id)
  if (file.exists(path) && !cfg$overwrite) {
    old <- tryCatch(readRDS(path), error = function(e) NULL)
    if (!is.null(old)) return(old)
    unlink(path)
  }
  dat <- make_dataset(rep_id)
  saveRDS(dat, path, compress = "xz")
  dat
}

make_folds <- function(n, nfolds, seed) {
  set.seed(seed)
  sample(rep(seq_len(nfolds), length.out = n))
}

sgpl_lambda_sequence <- function(dat, alpha) {
  W0 <- cbind(1, dat$Z_train)
  fit0 <- lm.fit(W0, dat$y_train)
  coef0 <- fit0$coefficients
  coef0[is.na(coef0)] <- 0
  residual0 <- dat$y_train - as.numeric(W0 %*% coef0)
  score <- vapply(seq_len(dat$p), function(j) {
    a <- sum(dat$X_train[, j] * residual0) / dat$n
    b <- as.numeric(crossprod(
      dat$Z_train, dat$X_train[, j] * residual0
    )) / dat$n
    sqrt(a^2 + sum(b^2))
  }, numeric(1))
  lambda_max <- max(score) / max(1 - alpha, 1e-6)
  exp(seq(
    log(lambda_max), log(lambda_max * cfg$lambda_min_ratio),
    length.out = cfg$nlambda
  ))
}

lambda_grid_path <- function(dat, method) {
  file.path(
    cfg$output_dir, "lambda_grids",
    sprintf("%s_%s_alpha%03d.rds", dat$id, method, round(100 * cfg$alpha))
  )
}

standardize_columns <- function(A) {
  A <- scale(as.matrix(A), center = TRUE, scale = TRUE)
  A[!is.finite(A)] <- 0
  A
}

make_svreg_lambda_sequence <- function(dat, method, alpha) {
  if (!method %in% c("PL", "GPL")) stop("Unknown method: ", method)

  Xs <- standardize_columns(dat$X_train)
  Zs <- standardize_columns(dat$Z_train)
  yc <- as.numeric(dat$y_train - mean(dat$y_train))
  n <- length(yc)

  score <- matrix(0, nrow = ncol(Xs), ncol = ncol(Zs) + 1L)
  score[, 1L] <- as.numeric(crossprod(Xs, yc)) / n
  for (k in seq_len(ncol(Zs))) {
    XZ <- standardize_columns(Xs * Zs[, k])
    score[, k + 1L] <- as.numeric(crossprod(XZ, yc)) / n
  }

  candidates <- c(abs(score), sqrt(rowSums(score^2)))
  if (method == "GPL") {
    candidates <- c(
      candidates,
      vapply(split(seq_len(nrow(score)), dat$groups_x), function(ii) {
        sqrt(sum(score[ii, , drop = FALSE]^2)) / sqrt(length(ii))
      }, numeric(1))
    )
  }

  base_max <- max(candidates[is.finite(candidates)], 0)
  if (!is.finite(base_max) || base_max <= 0) {
    stop("Could not construct a positive lambda path for ", method, ".")
  }
  penalty_weight <- max(min(alpha, 1 - alpha), 1e-3)
  lambda_max <- 1.05 * base_max / penalty_weight
  exp(seq(
    log(lambda_max), log(lambda_max * cfg$lambda_min_ratio),
    length.out = cfg$nlambda
  ))
}

get_lambda_sequence <- function(dat, method) {
  path <- lambda_grid_path(dat, method)
  if (file.exists(path) && !cfg$overwrite) {
    old <- tryCatch(readRDS(path), error = function(e) NULL)
    if (is.numeric(old) && length(old) == cfg$nlambda &&
        all(is.finite(old)) && all(old > 0)) return(old)
  }
  lambda_seq <- if (method == "SGPL") {
    sgpl_lambda_sequence(dat, cfg$alpha)
  } else {
    make_svreg_lambda_sequence(dat, method, cfg$alpha)
  }
  saveRDS(lambda_seq, path, compress = "xz")
  lambda_seq
}

## Suppress ordinary printing and message() output from the three fitting
## engines while preserving warnings and errors.
quiet_console <- function(expr) {
  value <- NULL
  invisible(capture.output(
    value <- suppressMessages(force(expr)), type = "output"
  ))
  value
}

## SGPL::SGPL_CV currently has no foldid argument. This Gaussian CV routine
## follows the package algorithm but accepts the shared fold vector explicitly.
sgpl_cv_shared <- function(dat, lambda_seq, foldid) {
  if (length(foldid) != dat$n || anyNA(foldid) ||
      !identical(sort(unique(as.integer(foldid))), seq_len(cfg$nfolds))) {
    stop("Invalid shared fold vector supplied to SGPL CV.")
  }

  cv_error <- matrix(NA_real_, cfg$nfolds, length(lambda_seq))
  cv_converged <- matrix(NA, cfg$nfolds, length(lambda_seq))
  for (fold in seq_len(cfg$nfolds)) {
    train <- foldid != fold
    valid <- !train
    warm_beta0 <- warm_theta0 <- warm_beta <- warm_Theta <- NULL

    for (li in seq_along(lambda_seq)) {
      fit <- SGPL::SGPL_fit(
        X = dat$X_train[train, , drop = FALSE],
        Z = dat$Z_train[train, , drop = FALSE],
        y = dat$y_train[train], family = "gaussian",
        lambda = lambda_seq[li], alpha = cfg$alpha,
        groups_x = dat$groups_x, groups_z = dat$groups_z,
        max_iter_out = cfg$sgpl_max_iter_out, max_iter_in = cfg$sgpl_max_iter_in,
        tol_out = cfg$sgpl_tol, tol_in = cfg$sgpl_tol,
        beta_init = warm_beta, Theta_init = warm_Theta,
        beta0_init = warm_beta0, theta0_init = warm_theta0,
        verbose = FALSE, cached = TRUE
      )
      eta <- SGPL::SGPL_predict(
        dat$X_train[valid, , drop = FALSE],
        dat$Z_train[valid, , drop = FALSE],
        fit$beta, fit$Theta, beta0 = fit$beta0, theta0 = fit$theta0
      )
      cv_error[fold, li] <- mean((dat$y_train[valid] - eta)^2)
      cv_converged[fold, li] <- isTRUE(fit$converged)
      warm_beta0 <- fit$beta0
      warm_theta0 <- fit$theta0
      warm_beta <- fit$beta
      warm_Theta <- fit$Theta
    }
  }

  cv_mean <- colMeans(cv_error)
  cv_se <- apply(cv_error, 2L, stats::sd) / sqrt(cfg$nfolds)
  best_idx <- which.min(cv_mean)
  eligible <- which(cv_mean <= cv_mean[best_idx] + cv_se[best_idx])
  idx_1se <- eligible[which.max(lambda_seq[eligible])]
  list(
    lambda_seq = lambda_seq, cv_mean = cv_mean, cv_se = cv_se,
    lambda_min = lambda_seq[best_idx], lambda_1se = lambda_seq[idx_1se],
    best_idx = best_idx, idx_1se = idx_1se,
    cv_error = cv_error, cv_converged = cv_converged,
    foldid = as.integer(foldid)
  )
}

extract_vector_at <- function(x, index, expected, label) {
  if (is.null(dim(x))) {
    out <- as.numeric(x)
  } else if (length(dim(x)) == 2L && nrow(x) == expected) {
    out <- as.numeric(x[, index])
  } else if (length(dim(x)) == 2L && ncol(x) == expected) {
    out <- as.numeric(x[index, ])
  } else {
    stop("Unexpected dimensions for ", label, ": ",
         paste(dim(x), collapse = " x "))
  }
  if (length(out) != expected) {
    stop(label, " has length ", length(out), "; expected ", expected, ".")
  }
  out
}

extract_scalar_at <- function(x, index, label) {
  x <- as.numeric(x)
  if (!length(x)) stop("Missing ", label, ".")
  if (length(x) == 1L) x else x[index]
}

extract_theta_at <- function(x, index, p, K, label) {
  d <- dim(x)
  if (is.null(d)) stop("Missing dimensions for ", label, ".")
  if (length(d) == 2L) {
    out <- as.matrix(x)
  } else if (length(d) == 3L && d[1L] == p && d[2L] == K) {
    out <- x[, , index, drop = FALSE][, , 1L]
  } else if (length(d) == 3L && d[1L] == K && d[2L] == p) {
    out <- x[, , index, drop = FALSE][, , 1L]
  } else {
    stop("Unexpected dimensions for ", label, ": ", paste(d, collapse = " x "))
  }
  if (identical(dim(out), c(p, K))) return(t(out))
  if (identical(dim(out), c(K, p))) return(out)
  stop(label, " produced ", paste(dim(out), collapse = " x "),
       "; expected p x K or K x p.")
}

extract_svreg_fit <- function(cv, dat, method) {
  lambda_selected <- cv$lambda_1se
  if (is.null(lambda_selected) || !is.finite(lambda_selected)) {
    stop(method, " CV did not return a finite lambda_1se.")
  }
  index <- which.min(abs(as.numeric(cv$lambda_seq) - lambda_selected))

  beta <- extract_vector_at(
    cv$beta_raw_mat %||% cv$beta_mat, index, dat$p, paste0(method, " beta")
  )
  Theta <- extract_theta_at(
    cv$theta_raw_mat %||% cv$theta_mat, index, dat$p, dat$K,
    paste0(method, " theta")
  )
  beta0 <- extract_scalar_at(
    cv$beta0_raw_vec %||% cv$beta0_vec, index, paste0(method, " beta0")
  )
  theta0 <- extract_vector_at(
    cv$theta0_raw_vec %||% cv$theta0_vec, index, dat$K,
    paste0(method, " theta0")
  )

  n_iter_sel <- if (is.null(cv$n_iter)) NA_integer_ else as.integer(cv$n_iter[index])
  all_iters <- c(cv$n_iter, cv$n_iter_folds)
  cap_hits <- if (length(all_iters)) sum(all_iters >= cfg$svreg_iter) else NA_integer_
  if (isTRUE(cap_hits > 0L)) {
    warning(sprintf("%s, %s: %d fit(s) along the full/CV paths hit the %d-iteration cap.",
                    dat$id, method, cap_hits, cfg$svreg_iter), call. = FALSE)
  }

  list(
    method = method,
    alpha = cfg$alpha,
    lambda = as.numeric(lambda_selected),
    beta = beta,
    Theta = Theta,
    beta0 = beta0,
    theta0 = theta0,
    eta_test = linear_predictor(
      dat$X_test, dat$Z_test, beta, Theta, beta0, theta0
    ),
    ## Full-data fit at the selected lambda stopped before the iteration cap.
    converged = if (is.na(n_iter_sel)) NA else n_iter_sel < cfg$svreg_iter,
    n_iter = n_iter_sel,
    n_iter_path = as.integer(cv$n_iter),
    n_iter_folds = cv$n_iter_folds,
    cap_hits = cap_hits,
    fmin_path = as.numeric(cv$fmin_vec),
    cv = list(
      lambda_seq = as.numeric(cv$lambda_seq),
      cv_mean = cv$cvm %||% cv$cv_mean,
      cv_se = cv$cvse %||% cv$cvsd %||% cv$cv_se,
      lambda_min = cv$lambda_min,
      lambda_1se = cv$lambda_1se,
      foldid = as.integer(cv$foldid)
    )
  )
}

fit_sgpl <- function(dat, foldid) {
  lambda_seq <- get_lambda_sequence(dat, "SGPL")
  cv <- quiet_console(sgpl_cv_shared(dat, lambda_seq, foldid))
  lambda_selected <- cv$lambda_1se
  fit <- SGPL::SGPL_fit(
    X = dat$X_train, Z = dat$Z_train, y = dat$y_train,
    family = "gaussian", lambda = lambda_selected, alpha = cfg$alpha,
    groups_x = dat$groups_x, groups_z = dat$groups_z,
    max_iter_out = cfg$sgpl_max_iter_out, max_iter_in = cfg$sgpl_max_iter_in,
    tol_out = cfg$sgpl_tol, tol_in = cfg$sgpl_tol,
    use_screen = TRUE, verbose = FALSE, cached = TRUE
  )
  list(
    method = "SGPL", alpha = cfg$alpha, lambda = lambda_selected,
    beta = as.numeric(fit$beta), Theta = as.matrix(fit$Theta),
    beta0 = fit$beta0, theta0 = fit$theta0,
    eta_test = as.numeric(SGPL::SGPL_predict(
      dat$X_test, dat$Z_test, fit$beta, fit$Theta,
      beta0 = fit$beta0, theta0 = fit$theta0
    )),
    obj_path = fit$obj_path,
    converged = fit$converged,
    n_iter = fit$n_iter,
    ## Number of CV fits (fold x lambda) that did not report convergence.
    cap_hits = sum(!cv$cv_converged, na.rm = TRUE),
    cv = list(
      lambda_seq = cv$lambda_seq, cv_mean = cv$cv_mean,
      cv_se = cv$cv_se, lambda_min = cv$lambda_min,
      lambda_1se = cv$lambda_1se,
      foldid = as.integer(cv$foldid)
    )
  )
}

fit_pl <- function(dat, foldid) {
  lambda_seq <- get_lambda_sequence(dat, "PL")
  cv <- quiet_console(cv_plasso_cpp(
    dat$X_train, dat$Z_train, dat$y_train,
    lambda_seq = lambda_seq, foldid = foldid,
    alpha = cfg$alpha, tt = cfg$svreg_tt, zlinear = cfg$svreg_zlinear,
    tol = cfg$svreg_tol, iter = cfg$svreg_iter
  ))
  extract_svreg_fit(cv, dat, "PL")
}

fit_gpl <- function(dat, foldid) {
  lambda_seq <- get_lambda_sequence(dat, "GPL")
  cv <- quiet_console(cv_svReg_cpp(
    dat$X_train, dat$Z_train, dat$y_train,
    df_X = as.integer(table(dat$groups_x)),
    df_Z = as.integer(table(dat$groups_z)),
    lambda_seq = lambda_seq, foldid = foldid,
    alpha = cfg$alpha, tt = cfg$svreg_tt, zlinear = cfg$svreg_zlinear,
    tol = cfg$svreg_tol, iter = cfg$svreg_iter
  ))
  extract_svreg_fit(cv, dat, "GPL")
}

fit_path <- function(dat, method) {
  file.path(
    cfg$output_dir, "fits",
    sprintf("%s_%s_alpha%03d.rds", dat$id, method, round(100 * cfg$alpha))
  )
}

implementation_tag <- function(method) {
  switch(
    method,
    SGPL = sprintf("SGPL_package_cached_tol%.0e_out%d_in%d_v2", cfg$sgpl_tol,
                  cfg$sgpl_max_iter_out, cfg$sgpl_max_iter_in),
    PL = sprintf("svreg_cpp_fista_tol%.0e_iter%d_zlin%s_v4",
                 cfg$svreg_tol, cfg$svreg_iter, cfg$svreg_zlinear),
    GPL = sprintf("svreg_cpp_fista_tol%.0e_iter%d_zlin%s_v4",
                  cfg$svreg_tol, cfg$svreg_iter, cfg$svreg_zlinear),
    stop("Unknown method: ", method)
  )
}

get_fit <- function(dat, method, foldid) {
  path <- fit_path(dat, method)
  if (file.exists(path) && !cfg$overwrite) {
    old <- tryCatch(readRDS(path), error = function(e) NULL)
    ## Never reuse a fit produced by a different solver or settings.
    if (!is.null(old) && identical(old$implementation, implementation_tag(method))) {
      return(old)
    }
    unlink(path)
  }

  fit <- switch(
    method,
    SGPL = fit_sgpl(dat, foldid),
    PL = fit_pl(dat, foldid),
    GPL = fit_gpl(dat, foldid),
    stop("Unknown method: ", method)
  )
  fit$implementation <- implementation_tag(method)
  saveRDS(fit, path, compress = "xz")
  fit
}

support_stats <- function(estimate, truth, tol) {
  selected <- abs(estimate) > tol
  active <- abs(truth) > 0
  tp <- sum(selected & active)
  fp <- sum(selected & !active)
  fn <- sum(!selected & active)
  tn <- sum(!selected & !active)
  precision <- if (tp + fp == 0L) NA_real_ else tp / (tp + fp)
  recall <- if (tp + fn == 0L) NA_real_ else tp / (tp + fn)
  f1 <- if (tp + fp + fn == 0L) NA_real_ else 2 * tp / (2 * tp + fp + fn)
  c(TP = tp, FP = fp, FN = fn, TN = tn,
    Precision = precision, Recall = recall, F1 = f1)
}

evaluate_fit <- function(dat, fit) {
  beta_s <- support_stats(fit$beta, dat$beta_true, cfg$support_tol)
  theta_s <- support_stats(fit$Theta, dat$Theta_true, cfg$support_tol)
  hierarchy <- all(
    colSums(abs(fit$Theta) > cfg$support_tol) == 0L |
      abs(fit$beta) > cfg$support_tol
  )

  group_true <- vapply(split(seq_len(dat$p), dat$groups_x), function(j) {
    any(dat$beta_true[j] != 0) ||
      any(dat$Theta_true[, j, drop = FALSE] != 0)
  }, logical(1))
  group_hat <- vapply(split(seq_len(dat$p), dat$groups_x), function(j) {
    any(abs(fit$beta[j]) > cfg$support_tol) ||
      any(abs(fit$Theta[, j, drop = FALSE]) > cfg$support_tol)
  }, logical(1))
  group_s <- support_stats(group_hat, group_true, 0.5)

  data.frame(
    id = dat$id, regime = dat$regime,
    n = dat$n, p = dat$p, K = dat$K, expanded_dimension = dat$p * (dat$K + 1L),
    rep = dat$rep, method = fit$method, alpha = fit$alpha,
    lambda = fit$lambda,
    Test_MSE = mean((dat$y_test - fit$eta_test)^2),
    Excess_MSE = mean((dat$mu_test - fit$eta_test)^2),
    R2 = 1 - sum((dat$y_test - fit$eta_test)^2) /
      sum((dat$y_test - mean(dat$y_test))^2),
    Beta_MSE = mean((fit$beta - dat$beta_true)^2),
    Theta_MSE = mean((fit$Theta - dat$Theta_true)^2),
    Beta_Precision = beta_s["Precision"],
    Beta_Recall = beta_s["Recall"], Beta_F1 = beta_s["F1"],
    Theta_Precision = theta_s["Precision"],
    Theta_Recall = theta_s["Recall"], Theta_F1 = theta_s["F1"],
    Group_Precision = group_s["Precision"],
    Group_Recall = group_s["Recall"], Group_F1 = group_s["F1"],
    Hierarchy = hierarchy,
    N_Beta = sum(abs(fit$beta) > cfg$support_tol),
    N_Theta = sum(abs(fit$Theta) > cfg$support_tol),
    Converged = fit$converged %||% NA,
    N_Iter = as.integer(fit$n_iter %||% NA_integer_)[1L],
    Cap_Hits = as.integer(fit$cap_hits %||% NA_integer_)[1L],
    error = NA_character_,
    stringsAsFactors = FALSE, check.names = FALSE
  )
}

fit_and_evaluate <- function(dat, method, foldid) {
  tryCatch(
    evaluate_fit(dat, get_fit(dat, method, foldid)),
    error = function(e) {
      if (cfg$fail_fast) stop(e)
      data.frame(
        id = dat$id, regime = dat$regime,
        n = dat$n, p = dat$p, K = dat$K,
        expanded_dimension = dat$p * (dat$K + 1L),
        rep = dat$rep, method = method, alpha = cfg$alpha,
        lambda = NA_real_, Test_MSE = NA_real_, Excess_MSE = NA_real_,
        R2 = NA_real_, Beta_MSE = NA_real_, Theta_MSE = NA_real_,
        Beta_Precision = NA_real_, Beta_Recall = NA_real_, Beta_F1 = NA_real_,
        Theta_Precision = NA_real_, Theta_Recall = NA_real_, Theta_F1 = NA_real_,
        Group_Precision = NA_real_, Group_Recall = NA_real_, Group_F1 = NA_real_,
        Hierarchy = NA, N_Beta = NA_integer_, N_Theta = NA_integer_,
        Converged = NA, N_Iter = NA_integer_, Cap_Hits = NA_integer_, error = conditionMessage(e),
        stringsAsFactors = FALSE
      )
    }
  )
}

metric_names <- c(
  "Test_MSE", "Excess_MSE", "R2", "Beta_MSE", "Theta_MSE",
  "Beta_Precision", "Beta_Recall", "Beta_F1",
  "Theta_Precision", "Theta_Recall", "Theta_F1",
  "Group_Precision", "Group_Recall", "Group_F1", "Hierarchy"
)

summarise_results <- function(x) {
  out <- lapply(split(x, x$method), function(d) {
    stats <- unlist(lapply(metric_names, function(metric) {
      z <- as.numeric(d[[metric]])
      setNames(
        c(mean(z, na.rm = TRUE), sd(z, na.rm = TRUE), median(z, na.rm = TRUE)),
        paste(metric, c("mean", "sd", "median"), sep = "_")
      )
    }))
    data.frame(
      method = d$method[1L],
      n_total = nrow(d),
      n_success = sum(is.na(d$error) | d$error == ""),
      as.list(stats), check.names = FALSE
    )
  })
  do.call(rbind, out)
}

result_rows <- list()
row_index <- 0L
partial_path <- file.path(cfg$output_dir, "results", paste0("comparison_partial_", alpha_tag, ".rds"))

message(sprintf(
  "Starting paired comparison (grouped low-dimensional scenario): n=%d, p=%d, K=%d, p(K+1)=%d, replications=%d",
  cfg$n, cfg$p, cfg$K, cfg$p * (cfg$K + 1L), cfg$n_rep
))

for (rep_id in seq_len(cfg$n_rep)) {
  dat <- get_dataset(rep_id)
  fold_seed <- dat$seed + 500000L
  foldid <- make_folds(dat$n, cfg$nfolds, fold_seed)

  message(sprintf("Replication %02d/%02d", rep_id, cfg$n_rep))
  for (method in cfg$methods) {
    started <- proc.time()[["elapsed"]]
    message(sprintf("  %-4s: starting", method))
    row_index <- row_index + 1L
    result_rows[[row_index]] <- fit_and_evaluate(dat, method, foldid)
    elapsed <- proc.time()[["elapsed"]] - started
    message(sprintf("  %-4s: completed in %.1f seconds", method, elapsed))

    ## Checkpoint after every method, not only after every replication.
    saveRDS(do.call(rbind, result_rows), partial_path, compress = "xz")
  }
}

comparison_long <- do.call(rbind, result_rows)
comparison_summary <- summarise_results(comparison_long)

saveRDS(
  comparison_long,
  file.path(cfg$output_dir, "results", paste0("comparison_long_", alpha_tag, ".rds")),
  compress = "xz"
)
write.csv(
  comparison_long,
  file.path(cfg$output_dir, "results", paste0("comparison_long_", alpha_tag, ".csv")),
  row.names = FALSE
)
saveRDS(
  comparison_summary,
  file.path(cfg$output_dir, "results", paste0("comparison_summary_", alpha_tag, ".rds")),
  compress = "xz"
)
write.csv(
  comparison_summary,
  file.path(cfg$output_dir, "results", paste0("comparison_summary_", alpha_tag, ".csv")),
  row.names = FALSE
)

message("Completed. Results are in: ", normalizePath(cfg$output_dir))
