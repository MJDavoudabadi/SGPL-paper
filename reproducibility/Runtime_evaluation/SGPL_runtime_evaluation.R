## Runtime evaluation of the SGPL solver with and without blockwise updating
## (Section G of the supplementary material).
##
## Compares SGPL_fit(cached = TRUE), which calls fast_sgpl_fit_cpp6, with
## SGPL_fit(cached = FALSE), which calls the uncached reference solver
## sgpl_fit_cpp. Both minimise the same profiled SGPL objective.
##
## Design:
##   * rows of X and Z have AR(1) correlation rho = 0.5; groups are contiguous
##     and of size 2 (p_l = p_g = 2).
##   * beta0* = 0 and theta0* = 0, with (beta0, theta0) still estimated.
##   * a quarter of the predictor groups are active (at least one). In each active
##     group only the first predictor is active, with beta = +1 or -1 alternating
##     across active groups. It is modified by the first modifier, theta = 0.5 * beta.
##   * noise sd sigma = 1.
##   * 50 replicate datasets per configuration.
##
## Fitting and timing:
##   * alpha = 0.8; lambda = 0.04 * lambda_max from compute_lambda_max(). Larger
##     fractions give all-zero fits in the small-n configurations.
##   * tol_out = tol_in = 1e-6, max_iter_out = 10000, max_iter_in = 100, zero
##     starting values, screening on. Both solvers use the same data and settings.
##   * runtime is elapsed time from system.time(), summarised by the median.
##   * short fits are repeated k times inside system.time() and the elapsed time is
##     divided by k, with k chosen per dataset so that one block of fits of the
##     cached solver takes about 0.2 s or more. The same k is used for both solvers.
##   * the order of the two solvers alternates across replications, after one
##     untimed warm-up fit.
##
## Timings depend on the computer, so they will not match the paper exactly.
## Results are saved after each configuration, so an interrupted run resumes.
## Run on an otherwise idle computer, one R session only (no parallel jobs):
## parallel runs distort timings.

library(SGPL)
stopifnot("cached" %in% names(formals(SGPL_fit)))

out_dir <- "runtime_results_lambda004"
dir.create(out_dir, showWarnings = FALSE)
n_rep <- 50
rho <- 0.5; sigma <- 1; alpha <- 0.8; lambda_frac <- 0.04
ctrl <- list(max_iter_out = 10000, max_iter_in = 100, tol_out = 1e-6, tol_in = 1e-6)

configs <- rbind(
  data.frame(scenario = "n", n = c(100, 300, 1000, 3000, 10000), p = 40, K = 40),
  data.frame(scenario = "p", n = 100, p = c(10, 20, 40, 80, 160), K = 20),
  data.frame(scenario = "K", n = 100, p = 20, K = c(10, 20, 40, 80)))
configs$L <- configs$p / 2; configs$G <- configs$K / 2

ar1 <- function(n, d, rho) {                 # rows ~ N(0, Sigma), Sigma_jk = rho^|j-k|
  M <- matrix(rnorm(n * d), n, d)
  if (d > 1) for (j in 2:d) M[, j] <- rho * M[, j - 1] + sqrt(1 - rho^2) * M[, j]
  M
}

make_data <- function(n, p, K, seed) {
  set.seed(seed)
  X <- ar1(n, p, rho); Z <- ar1(n, K, rho)
  gx <- rep(seq_len(p / 2), each = 2); gz <- rep(seq_len(K / 2), each = 2)
  beta <- numeric(p); Theta <- matrix(0, K, p)
  act <- seq_len(max(1, round(max(gx) / 4)))           # active predictor groups
  for (a in seq_along(act)) {
    j <- which(gx == act[a])[1]                         # first member only
    beta[j] <- (-1)^(a + 1); Theta[1, j] <- 0.5 * beta[j]
  }
  mu <- drop(X %*% beta) + rowSums(X * (Z %*% Theta))   # beta0* = 0, theta0* = 0
  list(X = X, Z = Z, y = mu + rnorm(n, sd = sigma), gx = gx, gz = gz)
}

fit_one <- function(d, lambda, cached)
  do.call(SGPL_fit, c(list(X = d$X, Z = d$Z, y = d$y, family = "gaussian", lambda = lambda,
                           alpha = alpha, groups_x = d$gx, groups_z = d$gz, cached = cached,
                           verbose = FALSE), ctrl))

objective <- function(f, d, lambda) {                  # SGPL objective (4) at a fit
  eta <- SGPL_predict(d$X, d$Z, f$beta, f$Theta, f$beta0, f$theta0)
  l1 <- lambda * (1 - alpha); l2 <- lambda * alpha; K <- ncol(d$Z); pen <- 0
  for (l in unique(d$gx)) { J <- which(d$gx == l); pl <- length(J)
    pen <- pen + l1 * sqrt(pl) * sqrt(sum(f$beta[J]^2) + sum(f$Theta[, J]^2))
    for (g in unique(d$gz)) { G <- which(d$gz == g)
      pen <- pen + l1 * sqrt(pl * length(G) / (1 + K)) * sqrt(sum(f$Theta[G, J]^2)) } }
  pen <- pen + l1 * sum(sqrt(f$beta^2 + colSums(f$Theta^2))) + l2 * (sum(abs(f$beta)) + sum(abs(f$Theta)))
  mean((d$y - eta)^2) / 2 + pen
}

## untimed warm-up
d0 <- make_data(100, 10, 10, 1)
invisible(fit_one(d0, 0.1, TRUE)); invisible(fit_one(d0, 0.1, FALSE))

for (i in seq_len(nrow(configs))) {
  cf <- configs[i, ]
  file <- file.path(out_dir, sprintf("runtime_%s_n%d_p%d_K%d.csv", cf$scenario, cf$n, cf$p, cf$K))
  if (file.exists(file)) next
  rows <- vector("list", n_rep)
  for (r in seq_len(n_rep)) {
    d <- make_data(cf$n, cf$p, cf$K, seed = 100000 * i + r)
    lam <- lambda_frac * compute_lambda_max(d$X, d$Z, d$y, d$gx, d$gz, alpha = alpha)
    order <- if (r %% 2 == 1) c(TRUE, FALSE) else c(FALSE, TRUE)
    t1 <- system.time(fit_one(d, lam, TRUE))[["elapsed"]]          # calibration, not used
    k <- max(1, ceiling(0.2 / max(t1, 1e-3)))
    res <- list()
    for (cached in order) {
      tm <- system.time(for (b in seq_len(k)) f <- fit_one(d, lam, cached))[["elapsed"]] / k
      res[[if (cached) "cached" else "uncached"]] <- list(time = tm, fit = f)
    }
    fc <- res$cached$fit; fu <- res$uncached$fit
    rows[[r]] <- data.frame(cf, rep = r, lambda = lam, k = k,
      time_cached = res$cached$time, time_uncached = res$uncached$time,
      iter_cached = fc$n_iter, iter_uncached = fu$n_iter,
      conv_cached = fc$converged, conv_uncached = fu$converged,
      obj_cached = objective(fc, d, lam), obj_uncached = objective(fu, d, lam),
      max_coef_diff = max(abs(c(fc$beta - fu$beta, fc$Theta - fu$Theta))),
      nonzero = sum(c(fc$beta, fc$Theta) != 0))
  }
  out <- do.call(rbind, rows); write.csv(out, file, row.names = FALSE)
  message(sprintf("%s: n=%d p=%d K=%d  median time cached %.3fs, uncached %.3fs",
                  cf$scenario, cf$n, cf$p, cf$K, median(out$time_cached), median(out$time_uncached)))
}

## ---- Summary ------------------------------------------------------------------
res <- do.call(rbind, lapply(list.files(out_dir, "^runtime_.*csv$", full.names = TRUE), read.csv))
write.csv(res, "runtime_all_replications.csv", row.names = FALSE)
summ <- do.call(rbind, lapply(split(res, list(res$scenario, res$n, res$p, res$K), drop = TRUE), function(d)
  data.frame(scenario = d$scenario[1], n = d$n[1], p = d$p[1], K = d$K[1],
             median_cached = median(d$time_cached), median_uncached = median(d$time_uncached),
             median_speedup = median(d$time_uncached / d$time_cached),
             not_converged = sum(!d$conv_cached) + sum(!d$conv_uncached),
             max_rel_obj_diff = max(abs(d$obj_cached - d$obj_uncached) / abs(d$obj_uncached)),
             max_coef_diff = max(d$max_coef_diff),
             median_nonzero = median(d$nonzero), empty_fits = sum(d$nonzero == 0))))
summ <- summ[order(match(summ$scenario, c("p", "K", "n")), summ$n, summ$p, summ$K), ]
write.csv(summ, "runtime_summary.csv", row.names = FALSE)
print(summ, digits = 3, row.names = FALSE)
if (any(summ$empty_fits > 0)) warning("Some fits selected no coefficients; see empty_fits.")
if (any(summ$not_converged > 0)) warning("Some fits did not converge; see not_converged.")
cat("\nBoth solvers should reach the same solution: max_rel_obj_diff and max_coef_diff",
    "should be close to 0 (differences reflect only the stopping tolerances).\n")

## ---- Figure (panels in the order of the caption: p, K, n) ----------------------
png("runtime_eval.png", width = 2400, height = 800, res = 200)
par(mfrow = c(1, 3), mar = c(4.2, 4.2, 2.5, 1))
for (s in c("p", "K", "n")) {
  d <- summ[summ$scenario == s, ]; x <- d[[s]]
  yl <- range(c(d$median_cached, d$median_uncached))
  plot(x, d$median_uncached, log = "xy", type = "b", pch = 1, lty = 2, ylim = yl,
       xlab = s, ylab = "Median elapsed time (s)",
       main = c(p = "Number of predictors", K = "Number of modifiers", n = "Sample size")[s])
  lines(x, d$median_cached, type = "b", pch = 16, lty = 1)
  if (s == "p") legend("topleft", c("Without caching", "With caching"), pch = c(1, 16),
                       lty = c(2, 1), bty = "n")
}
invisible(dev.off())
