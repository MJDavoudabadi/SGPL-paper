## ACC-CN500: SGPL, PL and GPL compared on identical cross-validation folds.
## SGPL: the package in this repository. PL and GPL: the
## accelerated solver svreg_fast.cpp used in the simulation study.
##
## Reads ACC_CN500_SGPL_grouped_data.rds and renames its elements:
##   mX -> X, mZ -> Z, vy -> y, groups_x -> chromosome groups, groups_z -> groups_z
## The .rds file and svreg_fast.cpp are in the same folder as this script.
## Set the working directory to that folder, then source this file.
## Data source: TCGA adrenocortical carcinoma, obtained through curatedTCGAData.

data_dir <- "."       # folder containing the .rds file
drop_chr20 <- FALSE   # TRUE: remove the two chromosome-20 genes, SNRPB2 and PLCB1

library(SGPL)
stopifnot("zlinear" %in% names(formals(SGPL_fit)))   # i.e. the current version
Rcpp::sourceCpp("svreg_fast.cpp")

if (!exists("alpha_acc")) alpha_acc <- 0.5
if (!exists("n_repeats")) n_repeats <- 10
nfolds <- 5; nlambda <- 25

f <- file.path(data_dir, "ACC_CN500_SGPL_grouped_data.rds")
if (!file.exists(f)) stop("Not found: ", f, ". Change data_dir at the top of this script.")
acc <- readRDS(f)
X <- as.matrix(acc$mX); Z <- as.matrix(acc$mZ); y <- as.numeric(acc$vy)
groups_z <- as.integer(acc$groups_z)
info <- acc$predictor_information
stopifnot(identical(as.character(info$gene), colnames(X)))
chrom <- as.integer(as.character(info$chromosome))
if (drop_chr20) { X <- X[, chrom != 20]; chrom <- chrom[chrom != 20] }
tag <- if (drop_chr20) "without_chr20" else "all_genes"
stopifnot(nrow(X) == length(y), nrow(Z) == length(y), length(chrom) == ncol(X),
          length(groups_z) == ncol(Z), !is.unsorted(groups_z))
## svReg_cpp() needs the columns of a group to be adjacent
ord <- order(chrom); X <- X[, ord]; groups_x <- match(chrom[ord], unique(chrom[ord]))
df_X <- as.integer(table(groups_x)); df_Z <- as.integer(table(groups_z))
cat("n =", nrow(X), " p =", ncol(X), " K =", ncol(Z), "\nChromosome group sizes:\n")
print(table(chrom))

## Standardization with training moments (population SD, as in svreg_fast.cpp)
moments <- function(M) { m <- colMeans(M); s <- sqrt(colMeans(sweep(M, 2, m)^2)); s[s == 0] <- 1; list(m = m, s = s) }
std <- function(M, q) sweep(sweep(M, 2, q$m), 2, q$s, "/")

## Upper bounds for lambda_max from the null scores (Section 4.3)
lambda_grid <- function(method, X, Z, y) {
  r <- qr.resid(qr(cbind(1, Z)), y); n <- length(y)
  g2 <- (colSums(X * r)^2 + colSums(crossprod(Z, X * r)^2)) / n^2     # squared norms of g_j
  top <- if (method == "GPL") max(sqrt(tapply(g2, groups_x, sum) / df_X)) else max(sqrt(g2))
  exp(seq(log(top / (1 - alpha_acc)), log(0.005 * top / (1 - alpha_acc)), length.out = nlambda))
}

## Predictions on (Xte, Zte) along the path; inputs are already standardized
path_predict <- function(method, X, Z, y, lam, Xte, Zte) {
  if (method == "SGPL") {
    b <- NULL; Th <- NULL; out <- matrix(NA_real_, nrow(Xte), length(lam))
    for (i in seq_along(lam)) {
      f <- SGPL_fit(X, Z, y, lambda = lam[i], alpha = alpha_acc, groups_x = groups_x, groups_z = groups_z,
                    max_iter_out = 1000, max_iter_in = 100, tol_out = 1e-6, tol_in = 1e-6,
                    beta_init = b, Theta_init = Th, verbose = FALSE)
      if (!f$converged) warning("SGPL did not converge at lambda = ", signif(lam[i], 3))
      b <- f$beta; Th <- f$Theta
      out[, i] <- SGPL_predict(Xte, Zte, f$beta, f$Theta, f$beta0, f$theta0)
    }
    return(out)
  }
  f <- if (method == "PL") plasso_cpp(X, Z, y, lam, alpha_acc, 0.1, TRUE, 1e-12, 20000L) else
    svReg_cpp(X, Z, y, df_X, df_Z, lam, alpha_acc, 0.1, TRUE, 1e-12, 20000L)
  sapply(seq_along(lam), function(i) as.numeric(f$beta0_raw_vec[i] + Zte %*% f$theta0_raw_vec[, i] +
    Xte %*% f$beta_raw_mat[, i] + rowSums(Xte * (Zte %*% t(f$theta_raw_mat[, , i])))))
}

methods <- c("PL", "GPL", "SGPL")
Xa <- std(X, moments(X)); Za <- std(Z, moments(Z))
lams <- sapply(methods, function(m) lambda_grid(m, Xa, Za, y), simplify = FALSE)

res <- list(); null_err <- numeric(n_repeats)
for (r in seq_len(n_repeats)) {
  set.seed(1000 + r); fold <- sample(rep(seq_len(nfolds), length.out = length(y)))
  err <- sapply(methods, function(m) matrix(NA_real_, nfolds, nlambda), simplify = FALSE); e0 <- numeric(nfolds)
  for (k in seq_len(nfolds)) {
    tr <- fold != k; qx <- moments(X[tr, ]); qz <- moments(Z[tr, ])
    e0[k] <- mean((y[!tr] - mean(y[tr]))^2)
    for (m in methods) {
      P <- path_predict(m, std(X[tr, ], qx), std(Z[tr, ], qz), y[tr], lams[[m]], std(X[!tr, ], qx), std(Z[!tr, ], qz))
      err[[m]][k, ] <- colMeans((y[!tr] - P)^2)
    }
  }
  null_err[r] <- mean(e0)
  for (m in methods) {
    cvm <- colMeans(err[[m]]); i <- which.min(cvm)
    res[[length(res) + 1]] <- data.frame(rep = r, method = m, lambda = lams[[m]][i], cv_error = cvm[i],
                                         fold_sd = sd(err[[m]][, i]), idx = i)
  }
  message("repeat ", r, " of ", n_repeats, " done")
}
res <- do.call(rbind, res)
cat("\nFive-fold CV error at lambda_min, over", n_repeats, "random fold assignments\n")
w <- reshape(res[c("rep", "method", "cv_error")], idvar = "rep", timevar = "method", direction = "wide")
tab <- do.call(rbind, lapply(methods, function(m) { d <- res[res$method == m, ]
  data.frame(method = m, mean_cv_error = mean(d$cv_error), sd_over_repeats = sd(d$cv_error), mean_fold_sd = mean(d$fold_sd)) }))
print(tab, digits = 4, row.names = FALSE)
cat("Intercept-only CV error:", round(mean(null_err), 4), "\n")
for (m in c("PL", "GPL")) { d <- w$cv_error.SGPL - w[[paste0("cv_error.", m)]]
  cat(sprintf("SGPL - %s: mean %.4f; SGPL lower in %d of %d repeats\n", m, mean(d), sum(d < 0), n_repeats)) }
write.csv(res, paste0("ACC_cv_by_repeat_", tag, ".csv"), row.names = FALSE); write.csv(tab, paste0("ACC_cv_summary_", tag, ".csv"), row.names = FALSE)
