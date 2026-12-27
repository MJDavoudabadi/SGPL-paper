## Semi-synthetic study: when does group information help SGPL?
##
## Real design:  ASVs (X, genus groups) and the macronutrient variables (Z: protein,
##               carbohydrate/sugar, fat) of the PD data, n = 168, p = 101, K = 10.
##               The 17 'other' nutrients are left out to keep the study affordable.
## Simulated:    Gaussian response with known effects in two active genera.
## Factor 1:     misgrouping pi = share of ASVs whose genus label is shuffled.
##               The data and the true effects stay the same; only the groups
##               given to the methods change. PL does not use predictor groups,
##               so it is fitted once and is the reference.
## Control:      SGPL0 = SGPL with every ASV and every modifier in its own group, so it has
##               SGPL's penalty form but no group information. SGPL - SGPL0 isolates the
##               value of the groups; SGPL - PL also contains the change of penalty.
##               The modifier groups stay correct at every pi.
## Factor 2:     within-group density. "sparse": 2 active ASVs per active genus.
##               "dense": all ASVs of the active genera.
## Tuning:       alpha is fixed at 0.5 for every method (as in Kim et al. 2021, svReg);
##               only lambda is chosen, by 5-fold CV.
## The main lambda rule (1se) and the support cutoff are those of the simulation study.
## The signal-to-noise ratio and |theta|/|beta| were chosen on separate replications
## (801-810) using PL only. After a 6-replication pilot (901-906), SGPL0 was added, the
## lambda grids were corrected (SGPL's path stopped too early) and alpha was changed from
## 0.8 to 0.5. Do not change the settings after seeing the main results.
## Results are saved after every replication, so an interrupted run resumes.
## Needs svreg_fast.cpp in the working directory.


out_dir  <- "semisynthetic_alpha05"
reps     <- 1:50
n_cores  <- max(1, parallel::detectCores() - 2)

cfg <- list(pi = c(0, 0.5, 1), density = c("sparse", "dense"),
            alpha = 0.5, snr = 4, train_frac = 0.75, n_active_genera = 2,
            genus_size = c(4, 7), n_active_sparse = 2,
            active_modifiers = c("PC", "EP"),   # 2 of the 3 protein variables
            theta_ratio = 0.5,                  # |theta| / |beta|
            nfolds = 5, nlambda = 20, lambda_ratio = 0.005, cutoff = 1e-4, seed0 = 5000)

## ---- One replication ---------------------------------------------------------
one_rep <- function(rep, cfg, pd_file, out_dir) {
  file <- file.path(out_dir, sprintf("rep_%04d.rds", rep))
  if (file.exists(file)) return(invisible(NULL))
  stopifnot("zlinear" %in% names(formals(SGPL::SGPL_fit)))
  if (!exists("svReg_cpp", mode = "function")) Rcpp::sourceCpp("svreg_fast.cpp", env = globalenv())

  e <- new.env(); load(pd_file, envir = e); Det <- e$PD$data_list
  X <- unclass(as.matrix(Det$Microbiome$ASV)); Z <- unclass(as.matrix(Det$Nutrition))
  genus <- sub(":o\\..*$", "", colnames(X)); genus[is.na(genus) | genus %in% c("", "NA")] <- "Unknown_Genus"
  zl <- tolower(colnames(Z)); gz <- rep(4L, ncol(Z))
  gz[grepl("^prot$|protein|^ep$|%ep|^pc$|p:c", zl)] <- 1L
  gz[grepl("carb|sugar|starch|fibre|fiber|^ec$|%ec", zl)] <- 2L
  gz[grepl("^fat$|lipid|satur|mono|poly|chol|^ef$|%ef", zl)] <- 3L
  Z <- Z[, gz < 4]; gz <- gz[gz < 4]                       # macronutrients only
  Z <- Z[, order(gz)]; gz <- sort(gz); df_Z <- as.integer(table(gz))      # adjacent groups
  n <- nrow(X); p <- ncol(X); K <- ncol(Z)
  moments <- function(M) { m <- colMeans(M); s <- sqrt(colMeans(sweep(M, 2, m)^2)); s[s < 1e-12] <- 1; list(m = m, s = s) }
  std <- function(M, q) sweep(sweep(M, 2, q$m), 2, q$s, "/")
  X <- std(X, moments(X)); Z <- std(Z, moments(Z)); stopifnot(cfg$active_modifiers %in% colnames(Z))

  set.seed(cfg$seed0 + rep)
  size <- table(genus); eligible <- setdiff(names(size)[size >= cfg$genus_size[1] & size <= cfg$genus_size[2]], "Unknown_Genus")
  active_genera <- sample(eligible, cfg$n_active_genera)
  tr <- seq_len(n) %in% sample(n, round(cfg$train_frac * n))
  fold <- sample(rep(seq_len(cfg$nfolds), length.out = sum(tr))); noise <- rnorm(n)
  signs <- matrix(sample(c(-1, 1), p * 3, replace = TRUE), p, 3); pick <- runif(p)
  ## nested shuffling: the ASVs shuffled at a smaller pi are also shuffled at a larger pi
  shuffle_order <- sample(p); shuffle_key <- runif(p)
  shuffled <- function(pi) { id <- shuffle_order[seq_len(round(pi * p))]; g <- genus
    if (length(id) > 1) g[id] <- genus[id][order(shuffle_key[id])]; g }

  ## every method starts at its own entry point (largest lambda with a non-empty model,
  ## found by bisection) and uses the same relative range
  lambda_grid <- function(m, X, Z, y, gx) {
    r <- y - mean(y); g2 <- (colSums(X * r)^2 + colSums(crossprod(Z, X * r)^2)) / length(y)^2
    empty <- function(l) { f <- fit_path(m, X, Z, y, exp(l), gx)[[1]]; !any(abs(f$b) > 1e-8) && !any(abs(f$th) > 1e-8) }
    hi <- log(4 * sqrt(sum(g2)) / (1 - cfg$alpha)); lo <- hi - log(1e5); stopifnot(empty(hi), !empty(lo))
    for (k in 1:12) { mid <- (hi + lo) / 2; if (empty(mid)) hi <- mid else lo <- mid }
    exp(seq(hi, hi + log(cfg$lambda_ratio), length.out = cfg$nlambda))
  }
  ## theta0 = 0 in the truth and in every fit, as in the PD application
  fit_path <- function(m, X, Z, y, lam, gx) {
    if (m != "PL" && m != "GPL") { gzz <- if (m == "SGPL0") seq_len(K) else gz; b <- NULL; Th <- NULL; out <- list()
      for (i in seq_along(lam)) {
        f <- SGPL::SGPL_fit(X, Z, y, lambda = lam[i], alpha = cfg$alpha, groups_x = gx, groups_z = gzz,
               max_iter_out = 2000, max_iter_in = 100, tol_out = 1e-6, tol_in = 1e-6,
               beta_init = b, Theta_init = Th, verbose = FALSE, zlinear = FALSE)
        b <- f$beta; Th <- f$Theta; out[[i]] <- list(b0 = f$beta0, b = as.numeric(b), th = Th, ok = f$converged) }
      return(out) }
    f <- if (m == "PL") plasso_cpp(X, Z, y, lam, cfg$alpha, 0.1, FALSE, 1e-12, 20000L) else
      svReg_cpp(X, Z, y, as.integer(table(gx)), df_Z, lam, cfg$alpha, 0.1, FALSE, 1e-12, 20000L)
    lapply(seq_along(lam), function(i) list(b0 = f$beta0_raw_vec[i], b = f$beta_raw_mat[, i],
                                            th = t(f$theta_raw_mat[, , i]), ok = TRUE))
  }
  pred <- function(g, X, Z) as.numeric(g$b0 + X %*% g$b + rowSums(X * (Z %*% g$th)))
  f1 <- function(est, true) if (!any(est)) 0 else 2 * sum(est & true) / (sum(est) + sum(true))

  evaluate <- function(m, labels, y, eta, beta, Theta) {
    o <- order(labels); gx <- match(labels[o], unique(labels[o])); Xo <- X[, o]        # adjacent groups
    qx <- moments(Xo[tr, ]); qz <- moments(Z[tr, ]); Xt <- std(Xo[tr, ], qx); Zt <- std(Z[tr, ], qz); yt <- y[tr]
    lam <- lambda_grid(m, Xt, Zt, yt, gx); err <- matrix(NA_real_, cfg$nfolds, cfg$nlambda)
    for (k in seq_len(cfg$nfolds)) { a <- fold != k; ax <- moments(Xt[a, ]); az <- moments(Zt[a, ])
      P <- fit_path(m, std(Xt[a, ], ax), std(Zt[a, ], az), yt[a], lam, gx)
      for (i in seq_along(lam)) err[k, i] <- mean((yt[!a] - pred(P[[i]], std(Xt[!a, ], ax), std(Zt[!a, ], az)))^2) }
    cvm <- colMeans(err); se <- apply(err, 2, sd) / sqrt(cfg$nfolds); i <- which.min(cvm); i1 <- which(cvm <= cvm[i] + se[i])[1]
    P <- fit_path(m, Xt, Zt, yt, lam[seq_len(i)], gx)
    do.call(rbind, lapply(c("1se", "min"), function(rule) { g <- P[[if (rule == "1se") i1 else i]]
      data.frame(method = m, rule = rule,
        excess_mse = mean((eta[!tr] - pred(g, std(Xo[!tr, ], qx), std(Z[!tr, ], qz)))^2),
        beta_f1 = f1(abs(g$b) > cfg$cutoff, beta[o] != 0), theta_f1 = f1(abs(g$th) > cfg$cutoff, Theta[, o] != 0),
        n_main = sum(abs(g$b) > cfg$cutoff), n_int = sum(abs(g$th) > cfg$cutoff), converged = g$ok,
        lambda_end = i == cfg$nlambda) }))
  }

  out <- list()
  for (dens in cfg$density) {
    act <- unlist(lapply(active_genera, function(g) { id <- which(genus == g)
      if (dens == "sparse") id[order(pick[id])][seq_len(cfg$n_active_sparse)] else id }))
    beta <- numeric(p); Theta <- matrix(0, K, p, dimnames = list(colnames(Z), colnames(X)))
    beta[act] <- signs[act, 1]
    Theta[cfg$active_modifiers, act] <- cfg$theta_ratio * t(signs[act, 2:3])
    eta <- as.numeric(X %*% beta + rowSums(X * (Z %*% Theta))); eta <- (eta - mean(eta)) / sd(eta)   # var(signal) = 1
    y <- eta + noise / sqrt(cfg$snr)
    add <- function(pi, r) out[[length(out) + 1]] <<- cbind(rep = rep, density = dens, pi = pi, n_active = length(act),
                                                            null_mse = mean((eta[!tr] - mean(y[tr]))^2), r)
    pl <- evaluate("PL", genus, y, eta, beta, Theta)
    s0 <- evaluate("SGPL0", sprintf("g%04d", seq_len(p)), y, eta, beta, Theta)
    for (pi in cfg$pi) { g <- shuffled(pi); add(pi, pl); add(pi, s0)
      for (m in c("GPL", "SGPL")) add(pi, evaluate(m, g, y, eta, beta, Theta)) }
  }
  saveRDS(do.call(rbind, out), file); invisible(NULL)
}

## ---- Run --------------------------------------------------------------------
dir.create(out_dir, showWarnings = FALSE)
if (!file.exists("svreg_fast.cpp")) stop("Put svreg_fast.cpp in the working directory.")
## PD data of Xu et al. (2023), downloaded once from the NEMoE repository
pd_file <- "PD.rda"
pd_url <- paste0("https://raw.githubusercontent.com/SydneyBioX/NEMoE/",
                 "cbb3c76955b730bf096045e66a5670caa47e8bcc/data/PD.rda")
if (!file.exists(pd_file)) download.file(pd_url, pd_file, mode = "wb")
cfg_file <- file.path(out_dir, "config.rds")       # never mix results from different settings
if (file.exists(cfg_file) && !identical(readRDS(cfg_file), cfg)) stop("Settings changed: use a new out_dir.")
saveRDS(cfg, cfg_file)
if (n_cores > 1) { cl <- parallel::makeCluster(min(n_cores, length(reps)))
  wd <- getwd(); parallel::clusterExport(cl, "wd"); parallel::clusterEvalQ(cl, setwd(wd))
  parallel::parLapplyLB(cl, reps, one_rep, cfg = cfg, pd_file = pd_file, out_dir = out_dir); parallel::stopCluster(cl)
} else for (r in reps) { one_rep(r, cfg, pd_file, out_dir); message("replication ", r, " done") }

## ---- Summary ------------------------------------------------------------------
res <- do.call(rbind, lapply(file.path(out_dir, sprintf("rep_%04d.rds", reps)), readRDS))
write.csv(res, file.path(out_dir, "all_replications.csv"), row.names = FALSE)
ms <- function(x) sprintf("%.3f (%.3f)", mean(x), sd(x))
tab <- aggregate(cbind(excess_mse, beta_f1, theta_f1, n_main, n_int) ~ method + pi + density + rule, res, ms)
tab <- tab[order(tab$rule, tab$density, tab$pi, tab$method), ]
cmp <- do.call(rbind, lapply(split(res, list(res$density, res$pi, res$rule)), function(d) {
  s <- d[d$method == "SGPL", ]; do.call(rbind, lapply(c("PL", "GPL", "SGPL0"), function(m) { o <- d[d$method == m, ]
    x <- s$excess_mse - o$excess_mse[match(s$rep, o$rep)]
    data.frame(density = s$density[1], pi = s$pi[1], rule = s$rule[1], contrast = paste("SGPL -", m),
               mean_diff = mean(x), se = sd(x) / sqrt(length(x)), sgpl_lower = sum(x < 0), n = length(x),
               p_wilcoxon = suppressWarnings(wilcox.test(x)$p.value)) })) }))
cmp <- cmp[order(cmp$rule, cmp$density, cmp$contrast, cmp$pi), ]
## Holm adjustment over the 18 comparisons within each lambda rule (p_adj in the paper)
cmp$p_holm <- ave(cmp$p_wilcoxon, cmp$rule, FUN = function(p) p.adjust(p, "holm"))
write.csv(tab, file.path(out_dir, "summary.csv"), row.names = FALSE); write.csv(cmp, file.path(out_dir, "paired.csv"), row.names = FALSE)

options(width = 130)
show <- function(title, rule) { cat("\n==", title, "==\n")
  print(tab[tab$rule == rule, c("density", "pi", "method", "excess_mse", "beta_f1", "theta_f1")], row.names = FALSE)
  cat("Paired differences in excess MSE (negative favours SGPL)\n")
  print(cmp[cmp$rule == rule, -3], digits = 2, row.names = FALSE) }
show("MAIN: lambda_1se", "1se")
show("Sensitivity: lambda_min", "min")
cat("\nExcess MSE of predicting the mean:", round(mean(res$null_mse), 3), "  SGPL fits not converged:", sum(!res$converged), "\n")
cat("Share of CV minima at the smallest lambda (should be near 0):\n"); print(tapply(res$lambda_end, res$method, mean), digits = 2)

pdf(file.path(out_dir, "misgrouping.pdf"), 7, 3.2); par(mfrow = c(1, 2), mar = c(4, 4, 2, 0.5))
m4 <- c("SGPL", "GPL", "PL", "SGPL0"); cols <- c("#0072B2", "#D55E00", "grey40", "#009E73"); pch4 <- c(16, 17, 1, 2)
a <- aggregate(excess_mse ~ method + pi + density, res[res$rule == "1se", ], mean)
for (d in cfg$density) {
  plot(NA, xlim = c(0, 1), ylim = range(a$excess_mse) * c(0.95, 1.3), xlab = "Share of ASVs with shuffled genus", ylab = "Excess MSE",
       main = if (d == "sparse") "Sparse within groups" else "Dense within groups")
  for (j in 1:4) { b <- a[a$method == m4[j] & a$density == d, ]; lines(b$pi, b$excess_mse, type = "b", lty = j, pch = pch4[j], col = cols[j], lwd = 2) }
  if (d == "sparse") legend("topleft", c("SGPL", "GPL", "PL", "SGPL0"), lty = 1:4, pch = pch4, col = cols, bty = "n", cex = 0.8, ncol = 2) }
invisible(dev.off())
