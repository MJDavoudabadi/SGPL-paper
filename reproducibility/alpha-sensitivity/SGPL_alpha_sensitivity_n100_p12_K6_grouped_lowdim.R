## SGPL sensitivity to the mixing parameter alpha: LOW-DIMENSIONAL setting
## (companion to Section 6.3, which uses the high-dimensional setting)
##
## Setting: the low-dimensional design of Section 6.1
##   n = 100, p = 12 (3 X groups of 4), K = 6 (2 Z groups of 3),
##   rho_x = 0.8, rho_z = 0.6, SNR = 5, n_test = 1000, 50 replications.
##
## The SAME 50 datasets and the SAME CV folds as the Section 6.1 comparison
## are used for every alpha, so results are paired across alpha:
##   * Datasets are read from the Section 6.1 output folder (source_dir).
##     Each one is also regenerated here and checked against the saved copy.
##   * Folds use the same seed as Section 6.1 (dataset seed + 500000).
##   * For alpha = 0.8 the saved Section 6.1 SGPL fits are reused, so the
##     alpha = 0.8 row reproduces the SGPL column of the Section 6.1 table
##     exactly; this is verified against source_dir/results/comparison_long.csv.
##
## Run from the folder that contains the Section 6.1 output folder
## (sgpl_pl_gpl_comparison_n100_p12_K6_grouped_lowdim_rho080_cpp).
## Only the SGPL package is needed. Interrupted runs resume where they stopped.

stopifnot(
  is.function(SGPL::SGPL_fit),
  is.function(SGPL::SGPL_predict)
)

cfg <- list(
  ## ---- alpha values to compare (must include reference_alpha) ----
  alpha_grid = c(0.2, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9),
  reference_alpha = 0.8,           # the alpha used in Sections 6.1-6.2
  ## ---- data-generating design: identical to Section 6.1 ----
  n = 100L,
  p = 12L,
  K = 6L,
  x_group_size = 4L,
  z_group_size = 3L,
  active_pos_within_group = list(c(1L, 2L, 3L), c(1L, 3L), integer(0)),
  n_modified_per_x_group = c(2L, 1L, 0L),
  z_group_for_x = c(1L, 2L, NA_integer_),
  z_active_per_group = 2L,
  n_rep = 50L,
  n_test = 1000L,
  nfolds = 5L,
  nlambda = 25L,
  lambda_min_ratio = 0.005,
  snr = 5,
  rho_x_within = 0.8,
  rho_z_within = 0.60,
  support_tol = 1e-4,
  master_seed = 20260929L,
  ## ---- SGPL solver settings: identical to Section 6.1 ----
  sgpl_tol = 1e-7,
  sgpl_max_iter_out = 1000L,
  sgpl_max_iter_in = 100L,
  ## ---- folders ----
  source_dir = "sgpl_pl_gpl_comparison_n100_p12_K6_grouped_lowdim_rho080_cpp",
  output_dir = "sgpl_alpha_sensitivity_n100_p12_K6_grouped_lowdim_rho080",
  overwrite = FALSE,
  fail_fast = TRUE
)

stopifnot(
  cfg$reference_alpha %in% cfg$alpha_grid,
  all(cfg$alpha_grid > 0 & cfg$alpha_grid < 1),
  !anyDuplicated(round(100 * cfg$alpha_grid))
)
if (!dir.exists(cfg$source_dir)) {
  warning("Section 6.1 folder '", cfg$source_dir, "' not found in ",
          getwd(), ". Datasets will be regenerated from the seeds and all ",
          "alpha values (including ", cfg$reference_alpha, ") will be refitted.",
          call. = FALSE, immediate. = TRUE)
}

dir.create(cfg$output_dir, recursive = TRUE, showWarnings = FALSE)
for (d in c("datasets", "fits", "lambda_grids", "results")) {
  dir.create(file.path(cfg$output_dir, d), showWarnings = FALSE)
}
saveRDS(cfg, file.path(cfg$output_dir, "simulation_config.rds"))

`%||%` <- function(x, y) if (is.null(x)) y else x

## ---------------------------------------------------------------------------
## Data generation (copied unchanged from the Section 6.1 script)
## ---------------------------------------------------------------------------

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

dataset_file <- function(rep_id) {
  sprintf("grouped_ld_p%04d_K%02d_n%04d_rep%02d.rds", cfg$p, cfg$K, cfg$n, rep_id)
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

same_data <- function(a, b) {
  fields <- c("X_train", "Z_train", "y_train", "X_test", "Z_test", "y_test",
              "mu_test", "beta_true", "Theta_true")
  all(vapply(fields, function(f) {
    isTRUE(all.equal(a[[f]], b[[f]], tolerance = 1e-12, check.attributes = FALSE))
  }, logical(1)))
}

## Use the Section 6.1 dataset when it exists (so every alpha sees exactly the
## data behind the Section 6.1 table); regenerate only if it is missing.
get_dataset <- function(rep_id) {
  path <- file.path(cfg$output_dir, "datasets", dataset_file(rep_id))
  if (file.exists(path) && !cfg$overwrite) {
    old <- tryCatch(readRDS(path), error = function(e) NULL)
    if (!is.null(old)) return(old)
  }
  regenerated <- make_dataset(rep_id)
  src <- file.path(cfg$source_dir, "datasets", dataset_file(rep_id))
  if (file.exists(src)) {
    dat <- readRDS(src)
    if (!same_data(dat, regenerated)) {
      warning(sprintf("Rep %d: regenerated data differ from the Section 6.1 ",
                      rep_id), "file; using the Section 6.1 file.", call. = FALSE)
    }
  } else {
    message(sprintf("Rep %d: Section 6.1 dataset not found; regenerated from seed %d.",
                    rep_id, cfg$master_seed + rep_id))
    dat <- regenerated
  }
  saveRDS(dat, path, compress = "xz")
  dat
}

make_folds <- function(n, nfolds, seed) {
  set.seed(seed)
  sample(rep(seq_len(nfolds), length.out = n))
}

## ---------------------------------------------------------------------------
## SGPL fitting (as in Section 6.1, with alpha passed explicitly)
## ---------------------------------------------------------------------------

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

file_stub <- function(dat, alpha) {
  sprintf("%s_SGPL_alpha%03d.rds", dat$id, round(100 * alpha))
}

get_lambda_sequence <- function(dat, alpha) {
  path <- file.path(cfg$output_dir, "lambda_grids", file_stub(dat, alpha))
  if (file.exists(path) && !cfg$overwrite) {
    old <- tryCatch(readRDS(path), error = function(e) NULL)
    if (is.numeric(old) && length(old) == cfg$nlambda &&
        all(is.finite(old)) && all(old > 0)) return(old)
  }
  lambda_seq <- sgpl_lambda_sequence(dat, alpha)
  saveRDS(lambda_seq, path, compress = "xz")
  lambda_seq
}

quiet_console <- function(expr) {
  value <- NULL
  invisible(capture.output(
    value <- suppressMessages(force(expr)), type = "output"
  ))
  value
}

sgpl_cv_shared <- function(dat, lambda_seq, foldid, alpha) {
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
        lambda = lambda_seq[li], alpha = alpha,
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

fit_sgpl <- function(dat, foldid, alpha) {
  lambda_seq <- get_lambda_sequence(dat, alpha)
  cv <- quiet_console(sgpl_cv_shared(dat, lambda_seq, foldid, alpha))
  lambda_selected <- cv$lambda_1se
  fit <- SGPL::SGPL_fit(
    X = dat$X_train, Z = dat$Z_train, y = dat$y_train,
    family = "gaussian", lambda = lambda_selected, alpha = alpha,
    groups_x = dat$groups_x, groups_z = dat$groups_z,
    max_iter_out = cfg$sgpl_max_iter_out, max_iter_in = cfg$sgpl_max_iter_in,
    tol_out = cfg$sgpl_tol, tol_in = cfg$sgpl_tol,
    use_screen = TRUE, verbose = FALSE, cached = TRUE
  )
  list(
    method = "SGPL", alpha = alpha, lambda = lambda_selected,
    beta = as.numeric(fit$beta), Theta = as.matrix(fit$Theta),
    beta0 = fit$beta0, theta0 = fit$theta0,
    eta_test = as.numeric(SGPL::SGPL_predict(
      dat$X_test, dat$Z_test, fit$beta, fit$Theta,
      beta0 = fit$beta0, theta0 = fit$theta0
    )),
    obj_path = fit$obj_path,
    converged = fit$converged,
    n_iter = fit$n_iter,
    cap_hits = sum(!cv$cv_converged, na.rm = TRUE),
    cv = list(
      lambda_seq = cv$lambda_seq, cv_mean = cv$cv_mean,
      cv_se = cv$cv_se, lambda_min = cv$lambda_min,
      lambda_1se = cv$lambda_1se,
      foldid = as.integer(cv$foldid)
    )
  )
}

## Same tag as Section 6.1, so a saved Section 6.1 fit is recognised as valid.
implementation_tag <- sprintf("SGPL_package_cached_tol%.0e_out%d_in%d_v2",
                              cfg$sgpl_tol, cfg$sgpl_max_iter_out,
                              cfg$sgpl_max_iter_in)

valid_fit <- function(path, alpha) {
  if (!file.exists(path)) return(NULL)
  old <- tryCatch(readRDS(path), error = function(e) NULL)
  if (!is.null(old) && identical(old$implementation, implementation_tag) &&
      isTRUE(all.equal(old$alpha, alpha))) old else NULL
}

get_fit <- function(dat, foldid, alpha) {
  path <- file.path(cfg$output_dir, "fits", file_stub(dat, alpha))
  if (!cfg$overwrite) {
    old <- valid_fit(path, alpha)
    if (!is.null(old)) return(old)
    ## Reference alpha: reuse the Section 6.1 SGPL fit when available.
    if (isTRUE(all.equal(alpha, cfg$reference_alpha))) {
      src <- valid_fit(file.path(cfg$source_dir, "fits", file_stub(dat, alpha)), alpha)
      if (!is.null(src)) {
        if (!identical(as.integer(src$cv$foldid), as.integer(foldid))) {
          stop(dat$id, ": Section 6.1 fit used different CV folds.")
        }
        saveRDS(src, path, compress = "xz")
        return(src)
      }
    }
  }
  fit <- fit_sgpl(dat, foldid, alpha)
  fit$implementation <- implementation_tag
  saveRDS(fit, path, compress = "xz")
  fit
}

## ---------------------------------------------------------------------------
## Evaluation (same measures as Section 6.1)
## ---------------------------------------------------------------------------

support_stats <- function(estimate, truth, tol) {
  selected <- abs(estimate) > tol
  active <- abs(truth) > 0
  tp <- sum(selected & active)
  fp <- sum(selected & !active)
  fn <- sum(!selected & active)
  tn <- sum(!selected & !active)
  precision <- if (tp + fp == 0L) NA_real_ else tp / (tp + fp)
  recall <- if (tp + fn == 0L) NA_real_ else tp / (tp + fn)
  f1 <- if (!is.finite(precision) || !is.finite(recall) ||
            precision + recall == 0) {
    NA_real_
  } else {
    2 * precision * recall / (precision + recall)
  }
  c(TP = tp, FP = fp, FN = fn, TN = tn,
    Precision = precision, Recall = recall, F1 = f1)
}

evaluate_fit <- function(dat, fit) {
  beta_s <- support_stats(fit$beta, dat$beta_true, cfg$support_tol)
  theta_s <- support_stats(fit$Theta, dat$Theta_true, cfg$support_tol)
  group_true <- vapply(split(seq_len(dat$p), dat$groups_x), function(j) {
    any(dat$beta_true[j] != 0) || any(dat$Theta_true[, j, drop = FALSE] != 0)
  }, logical(1))
  group_hat <- vapply(split(seq_len(dat$p), dat$groups_x), function(j) {
    any(abs(fit$beta[j]) > cfg$support_tol) ||
      any(abs(fit$Theta[, j, drop = FALSE]) > cfg$support_tol)
  }, logical(1))
  group_s <- support_stats(group_hat, group_true, 0.5)

  data.frame(
    id = dat$id, n = dat$n, p = dat$p, K = dat$K,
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
    N_Beta = sum(abs(fit$beta) > cfg$support_tol),
    N_Theta = sum(abs(fit$Theta) > cfg$support_tol),
    Converged = fit$converged %||% NA,
    N_Iter = as.integer(fit$n_iter %||% NA_integer_)[1L],
    Cap_Hits = as.integer(fit$cap_hits %||% NA_integer_)[1L],
    error = NA_character_,
    stringsAsFactors = FALSE, check.names = FALSE, row.names = NULL
  )
}

fit_and_evaluate <- function(dat, foldid, alpha) {
  tryCatch(
    evaluate_fit(dat, get_fit(dat, foldid, alpha)),
    error = function(e) {
      if (cfg$fail_fast) stop(e)
      data.frame(id = dat$id, n = dat$n, p = dat$p, K = dat$K, rep = dat$rep,
                 method = "SGPL", alpha = alpha, error = conditionMessage(e),
                 stringsAsFactors = FALSE)
    }
  )
}

metric_names <- c(
  "Test_MSE", "Excess_MSE", "R2", "Beta_MSE", "Theta_MSE",
  "Beta_Precision", "Beta_Recall", "Beta_F1",
  "Theta_Precision", "Theta_Recall", "Theta_F1",
  "Group_Precision", "Group_Recall", "Group_F1", "N_Beta", "N_Theta"
)

bind_rows_fill <- function(rows) {
  cols <- unique(unlist(lapply(rows, names)))
  do.call(rbind, lapply(rows, function(r) {
    r[setdiff(cols, names(r))] <- NA
    r[cols]
  }))
}

summarise_by <- function(x, by) {
  out <- lapply(split(x, x[[by]]), function(d) {
    stats <- unlist(lapply(metric_names, function(metric) {
      z <- as.numeric(d[[metric]])
      setNames(
        c(mean(z, na.rm = TRUE), sd(z, na.rm = TRUE), median(z, na.rm = TRUE)),
        paste(metric, c("mean", "sd", "median"), sep = "_")
      )
    }))
    data.frame(
      setNames(list(d[[by]][1L]), by),
      n_total = nrow(d),
      n_success = sum(is.na(d$error) | d$error == ""),
      final_fits_converged = sum(d$Converged %in% TRUE),
      cv_fits_not_converged = sum(d$Cap_Hits, na.rm = TRUE),
      as.list(stats), check.names = FALSE
    )
  })
  do.call(rbind, out)
}

## Paired comparison of each alpha with the reference alpha (same datasets).
paired_vs_reference <- function(x) {
  metrics <- c("Excess_MSE", "Beta_MSE", "Theta_MSE", "Beta_F1",
               "Theta_F1", "Group_F1")
  lower_better <- c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE)
  ref <- x[abs(x$alpha - cfg$reference_alpha) < 1e-9, ]
  out <- list()
  for (a in setdiff(sort(unique(x$alpha)), cfg$reference_alpha)) {
    cur <- x[abs(x$alpha - a) < 1e-9, ]
    m <- merge(cur, ref, by = "rep", suffixes = c("", ".ref"))
    for (i in seq_along(metrics)) {
      d <- m[[metrics[i]]] - m[[paste0(metrics[i], ".ref")]]
      d <- d[is.finite(d)]
      better <- if (lower_better[i]) sum(d < 0) else sum(d > 0)
      pval <- if (length(d) >= 2L && any(d != 0)) {
        suppressWarnings(stats::wilcox.test(d, exact = FALSE)$p.value)
      } else NA_real_
      out[[length(out) + 1L]] <- data.frame(
        alpha = a, reference_alpha = cfg$reference_alpha,
        metric = metrics[i], n_pairs = length(d),
        mean_difference = mean(d), median_difference = median(d),
        n_better_than_reference = better, wilcoxon_p = pval
      )
    }
  }
  do.call(rbind, out)
}

## ---------------------------------------------------------------------------
## Run
## ---------------------------------------------------------------------------

result_rows <- list()
partial_path <- file.path(cfg$output_dir, "results", "alpha_partial.rds")

message(sprintf(
  "SGPL alpha sensitivity: n=%d, p=%d, K=%d, alpha in {%s}, replications=%d",
  cfg$n, cfg$p, cfg$K, paste(cfg$alpha_grid, collapse = ", "), cfg$n_rep
))

for (rep_id in seq_len(cfg$n_rep)) {
  dat <- get_dataset(rep_id)
  foldid <- make_folds(dat$n, cfg$nfolds, dat$seed + 500000L)
  message(sprintf("Replication %02d/%02d", rep_id, cfg$n_rep))
  for (alpha in cfg$alpha_grid) {
    started <- proc.time()[["elapsed"]]
    result_rows[[length(result_rows) + 1L]] <- fit_and_evaluate(dat, foldid, alpha)
    message(sprintf("  alpha = %.2f: %.1f seconds", alpha,
                    proc.time()[["elapsed"]] - started))
    saveRDS(bind_rows_fill(result_rows), partial_path, compress = "xz")
  }
}

alpha_long <- bind_rows_fill(result_rows)
alpha_summary <- summarise_by(alpha_long, "alpha")
alpha_paired <- paired_vs_reference(alpha_long)

res <- file.path(cfg$output_dir, "results")
saveRDS(alpha_long, file.path(res, "alpha_long.rds"), compress = "xz")
write.csv(alpha_long, file.path(res, "alpha_long.csv"), row.names = FALSE)
write.csv(alpha_summary, file.path(res, "alpha_summary.csv"), row.names = FALSE)
if (!is.null(alpha_paired)) {
  write.csv(alpha_paired, file.path(res, "alpha_paired_vs_reference.csv"),
            row.names = FALSE)
}

## Check: the reference-alpha rows must reproduce the Section 6.1 SGPL rows.
src_csv <- file.path(cfg$source_dir, "results", "comparison_long.csv")
if (file.exists(src_csv)) {
  old <- read.csv(src_csv, stringsAsFactors = FALSE)
  old <- old[old$method == "SGPL", ]
  new <- alpha_long[abs(alpha_long$alpha - cfg$reference_alpha) < 1e-9, ]
  m <- merge(new, old, by = "rep", suffixes = c("", ".old"))
  check_cols <- c("lambda", "Test_MSE", "Excess_MSE", "Beta_MSE", "Theta_MSE",
                  "Beta_F1", "Theta_F1", "Group_F1")
  max_diff <- max(vapply(check_cols, function(v) {
    max(abs(m[[v]] - m[[paste0(v, ".old")]]))
  }, numeric(1)))
  if (nrow(m) == cfg$n_rep && max_diff < 1e-8) {
    message(sprintf("Check passed: alpha = %.2f reproduces the Section 6.1 SGPL ",
                    cfg$reference_alpha), "results in all ", nrow(m), " replications.")
  } else {
    warning(sprintf("alpha = %.2f does NOT reproduce Section 6.1 (matched reps = %d, ",
                    cfg$reference_alpha, nrow(m)),
            sprintf("max abs difference = %.3g).", max_diff), call. = FALSE)
  }
} else {
  message("Section 6.1 comparison_long.csv not found; reproduction check skipped.")
}

## Plot: mean +/- 1 SE across replications against alpha.
plot_metric_curves <- function(x, by, file, xlab, log_x = FALSE) {
  panels <- c(Excess_MSE = "Excess MSE", Beta_MSE = "Beta MSE",
              Theta_MSE = "Theta MSE", Beta_F1 = "Beta F1",
              Theta_F1 = "Theta F1", Group_F1 = "Group F1")
  grDevices::pdf(file, width = 9, height = 6)
  op <- graphics::par(mfrow = c(2, 3), mar = c(4, 4, 2, 1))
  on.exit({ graphics::par(op); grDevices::dev.off() })
  for (v in names(panels)) {
    s <- aggregate(x[[v]], list(level = x[[by]]), function(z) {
      z <- z[is.finite(z)]; c(m = mean(z), se = sd(z) / sqrt(length(z)))
    })
    lv <- s$level; m <- s$x[, "m"]; se <- s$x[, "se"]
    graphics::plot(lv, m, type = "b", pch = 19, xlab = xlab, ylab = panels[[v]],
                   ylim = range(c(m - se, m + se), na.rm = TRUE),
                   log = if (log_x) "x" else "", main = panels[[v]])
    suppressWarnings(graphics::arrows(lv, m - se, lv, m + se, angle = 90,
                                      code = 3, length = 0.03))
  }
}
plot_metric_curves(alpha_long, "alpha", file.path(res, "alpha_sensitivity.pdf"),
                   expression(alpha))

print(alpha_summary[, c("alpha", "final_fits_converged", "Excess_MSE_mean",
                        "Beta_F1_mean", "Theta_F1_mean", "Group_F1_mean",
                        "N_Beta_mean", "N_Theta_mean")], digits = 3, row.names = FALSE)
message("Completed. Results are in: ", normalizePath(cfg$output_dir))
