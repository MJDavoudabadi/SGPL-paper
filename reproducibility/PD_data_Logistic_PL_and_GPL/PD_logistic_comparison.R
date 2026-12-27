## PD microbiome data: logistic SGPL vs logistic PL vs logistic GPL
## SGPL: the package in this repository. PL and GPL: pl_gpl_logit.R / .cpp
##
## All methods share the response, design, groups, alpha, CV folds, CV loss and
## grid shape (25 log-spaced values from each method's own lambda_max down to
## 0.005 * lambda_max). zlinear applies to all three methods: TRUE includes the
## unpenalized modifier main effects theta0, FALSE fixes theta0 = 0.

library(SGPL)   # install the package from this repository first
if (!"zlinear" %in% names(formals(SGPL_fit)))
  stop("This SGPL version has no zlinear argument; install the updated package.")
source("pl_gpl_logit.R")


alpha     <- 0.5
zlinear   <- FALSE   # FALSE: theta0 = 0 (as in the paper); TRUE: theta0 estimated
n_repeats <- 5       # repeats of the nested 5-fold CV in Part 2
cutoff    <- 1e-6
tag       <- if (zlinear) "with_theta0" else "without_theta0"   # in output file names

## ---- Data --------------------------------------------------------------------
## PD data of Xu et al. (2023), downloaded once from the NEMoE repository
pd_file <- "PD.rda"
pd_url <- paste0("https://raw.githubusercontent.com/SydneyBioX/NEMoE/",
                 "cbb3c76955b730bf096045e66a5670caa47e8bcc/data/PD.rda")
if (!file.exists(pd_file)) download.file(pd_url, pd_file, mode = "wb")
load(pd_file)

Det <- PD$data_list
y <- as.numeric(as.character(Det$Response) %in% c("PD", "1", "Case", "case"))
X <- as.matrix(Det$Microbiome$ASV)
Z <- as.matrix(Det$Nutrition)

genus <- sub(":o\\..*$", "", colnames(X))
genus[is.na(genus) | genus == "" | genus == "NA"] <- "Unknown_Genus"
groups_x <- match(genus, sort(unique(genus)))

z_lower  <- tolower(colnames(Z))
groups_z <- rep(4L, ncol(Z))
groups_z[grepl("^prot$|protein|^ep$|%ep|^pc$|p:c", z_lower)] <- 1L
groups_z[grepl("carb|sugar|starch|fibre|fiber|^ec$|%ec", z_lower)] <- 2L
groups_z[grepl("^fat$|lipid|satur|mono|poly|chol|^ef$|%ef", z_lower)] <- 3L

standardize <- function(M, ref = M) {          # moments of ref (training data)
  s <- apply(ref, 2, sd); s[s == 0] <- 1
  sweep(sweep(M, 2, colMeans(ref)), 2, s, "/")
}

## ---- Helpers ----------------------------------------------------------------
cv_all <- function(X, Z, y) {
  invisible(capture.output(
    s <- SGPL_CV(X, Z, y, family = "binomial", alpha = alpha,
                 groups_x = groups_x, groups_z = groups_z, nfolds = 5, zlinear = zlinear)))
  list(SGPL = s,      # PL and GPL reuse the folds drawn by SGPL_CV
       PL   = PL_logit_CV(X, Z, y, alpha = alpha, foldid = s$foldid, zlinear = zlinear),
       GPL  = GPL_logit_CV(X, Z, y, alpha = alpha, groups_x = groups_x, groups_z = groups_z,
                           foldid = s$foldid, zlinear = zlinear))
}
fit_at <- function(method, X, Z, y, lambda) switch(method,
  SGPL = SGPL_fit(X, Z, y, family = "binomial", lambda = lambda, alpha = alpha,
                  groups_x = groups_x, groups_z = groups_z, max_iter_out = 5000,
                  max_iter_in = 100, verbose = FALSE, zlinear = zlinear),
  PL   = PL_logit_fit(X, Z, y, lambda, alpha, zlinear = zlinear),
  GPL  = GPL_logit_fit(X, Z, y, lambda, alpha, groups_x, groups_z, zlinear = zlinear))
auc <- function(y, s) {
  r <- rank(s); n1 <- sum(y == 1); n0 <- sum(y == 0)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
metrics <- function(y, eta) c(deviance = binomial_deviance(y, eta), AUC = auc(y, eta),
                              accuracy = mean((eta > 0) == (y == 1)))
methods <- c("SGPL", "PL", "GPL")

## ==== Part 1: CV on the full data, selected models ===========================
Xs <- standardize(X); Zs <- standardize(Z)
set.seed(123)
cv <- cv_all(Xs, Zs, y)

part1 <- do.call(rbind, lapply(methods, function(m) do.call(rbind,
  lapply(c("lambda_min", "lambda_1se"), function(rule) {
    i <- if (rule == "lambda_min") cv[[m]]$best_idx else cv[[m]]$idx_1se
    f <- fit_at(m, Xs, Zs, y, cv[[m]][[rule]])
    if (!f$converged) warning(m, " did not converge at ", rule)
    th <- abs(f$Theta) > cutoff; b <- abs(f$beta) > cutoff
    data.frame(method = m, rule = rule, lambda = cv[[m]][[rule]],
      CV_deviance = cv[[m]]$cv_mean[i], CV_se = cv[[m]]$cv_se[i],
      train_logloss = binomial_deviance(y, logit_predict(f, Xs, Zs)) / 2,
      n_main = sum(b), n_interactions = sum(th), n_ASV_with_interaction = sum(colSums(th) > 0),
      n_genera = length(unique(genus[b | colSums(th) > 0])))
  }))))
cat("\nPart 1: five-fold CV (shared folds) and fits to the full data\n")
print(part1, digits = 4, row.names = FALSE)
cat("Reference CV deviance, intercept only:", round(binomial_deviance(y, rep(qlogis(mean(y)), length(y))), 4), "\n")

fits <- sapply(methods, function(m) fit_at(m, Xs, Zs, y, cv[[m]]$lambda_min), simplify = FALSE)
B <- sapply(fits, `[[`, "beta"); Nint <- sapply(fits, function(f) colSums(abs(f$Theta) > cutoff))
colnames(Nint) <- paste0("n_int_", methods)
keep <- rowSums(abs(B) > cutoff) > 0 | rowSums(Nint) > 0
selected <- data.frame(ASV = colnames(X), genus = genus, round(B, 4), Nint)[keep, ]
selected <- selected[order(-apply(abs(B[keep, , drop = FALSE]), 1, max)), ]
cat("\nSelected ASVs at lambda_min: main effects and number of interactions\n")
print(selected, row.names = FALSE)

inter <- do.call(rbind, lapply(methods, function(m) {
  id <- which(abs(fits[[m]]$Theta) > cutoff, arr.ind = TRUE)
  if (!nrow(id)) return(NULL)
  data.frame(method = m, ASV = colnames(X)[id[, 2]], modifier = colnames(Z)[id[, 1]],
             z_group = groups_z[id[, 1]], theta = fits[[m]]$Theta[id], row.names = NULL)
}))

write.csv(part1, paste0("PD_part1_cv_", tag, ".csv"), row.names = FALSE)
write.csv(selected, paste0("PD_part1_selected_ASVs_", tag, ".csv"), row.names = FALSE)
if (!is.null(inter)) write.csv(inter, paste0("PD_part1_interactions_", tag, ".csv"), row.names = FALSE)

## ==== Part 2: repeated nested CV (out-of-sample comparison) ==================
## lambda is chosen inside each outer training set and test data are standardized
## with training moments. Slow part (about a minute per outer fold, mostly SGPL).
res <- list()
for (rep in seq_len(n_repeats)) {
  set.seed(1000 + rep)
  outer <- integer(length(y))
  for (cl in 0:1) outer[y == cl] <- sample(rep(1:5, length.out = sum(y == cl)))
  for (k in 1:5) {
    te <- outer == k; tr <- !te
    Xtr <- standardize(X[tr, ]); Xte <- standardize(X[te, ], X[tr, ])
    Ztr <- standardize(Z[tr, ]); Zte <- standardize(Z[te, ], Z[tr, ])
    icv <- cv_all(Xtr, Ztr, y[tr])
    add <- function(method, rule, eta, nsel = NA)
      res[[length(res) + 1L]] <<- data.frame(rep, fold = k, method, rule, t(metrics(y[te], eta)), n_ASVs = nsel)
    for (m in methods) for (rule in c("lambda_min", "lambda_1se")) {
      f <- fit_at(m, Xtr, Ztr, y[tr], icv[[m]][[rule]])
      add(m, rule, logit_predict(f, Xte, Zte),
          sum(abs(f$beta) > cutoff | colSums(abs(f$Theta) > cutoff) > 0))
    }
    add("Intercept only", "-", rep(qlogis(mean(y[tr])), sum(te)), 0)
    g <- suppressWarnings(glm.fit(cbind(1, Ztr), y[tr], family = binomial()))
    add("Nutrition only", "-", drop(cbind(1, Zte) %*% g$coefficients), 0)
    message("repeat ", rep, ", outer fold ", k, " done")
  }
  saveRDS(res, paste0("PD_part2_partial_", tag, ".rds"))
}
res <- do.call(rbind, res)
write.csv(res, paste0("PD_part2_nested_cv_folds_", tag, ".csv"), row.names = FALSE)

vars  <- c("deviance", "AUC", "accuracy", "n_ASVs")
byrep <- aggregate(res[vars], res[c("rep", "method", "rule")], mean)   # one value per repeat
m_ <- aggregate(byrep[vars], byrep[c("method", "rule")], mean)
s_ <- aggregate(byrep[vars[1:3]], byrep[c("method", "rule")], sd)
part2 <- merge(m_, s_, by = c("method", "rule"), suffixes = c("", "_sd"))
part2 <- part2[order(part2$rule, part2$deviance), ]
cat("\nPart 2: nested CV, mean and SD over", n_repeats, "repeats\n")
print(part2, digits = 3, row.names = FALSE)
write.csv(part2, paste0("PD_part2_nested_cv_", tag, ".csv"), row.names = FALSE)

## Paired differences in deviance (negative favours SGPL). Descriptive only: the
## outer folds share training data, so they are not independent replicates.
for (rule in c("lambda_min", "lambda_1se")) {
  d <- res[res$rule == rule, ]
  for (m in c("PL", "GPL")) {
    df <- d$deviance[d$method == "SGPL"] - d$deviance[d$method == m]
    cat(sprintf("%s, SGPL - %s: mean %.3f, SGPL lower in %d of %d outer folds\n",
                rule, m, mean(df), sum(df < 0), length(df)))
  }
}
