## Selection stability of SGPL, PL and GPL on the PD data (theta0 = 0).
## Refits each method to 200 stratified 80% subsamples at fixed lambda and counts
## how often each main effect and each interaction is selected. Takes a few minutes.
## Run PD_logistic_comparison.R first: it writes PD_part1_cv_without_theta0.csv.
## Needs pl_gpl_logit.R and pl_gpl_logit.cpp in the working directory.
library(SGPL)
if (!"zlinear" %in% names(formals(SGPL_fit))) stop("Install the SGPL version with zlinear.")
source("pl_gpl_logit.R")


alpha <- 0.5; n_sub <- 200; cutoff <- 1e-6
target <- "Fusicatenibacter:o.23"; modifiers <- c("PC", "EP")   # P:C and %EP

## ---- Data: same preparation as PD_logistic_comparison.R ----------------------
## PD data of Xu et al. (2023), downloaded once from the NEMoE repository
pd_file <- "PD.rda"
pd_url <- paste0("https://raw.githubusercontent.com/SydneyBioX/NEMoE/",
                 "cbb3c76955b730bf096045e66a5670caa47e8bcc/data/PD.rda")
if (!file.exists(pd_file)) download.file(pd_url, pd_file, mode = "wb")
load(pd_file)
Det <- PD$data_list
y <- as.numeric(as.character(Det$Response) %in% c("PD", "1", "Case", "case"))
X <- as.matrix(Det$Microbiome$ASV); Z <- as.matrix(Det$Nutrition)
genus <- sub(":o\\..*$", "", colnames(X))
genus[is.na(genus) | genus == "" | genus == "NA"] <- "Unknown_Genus"
groups_x <- match(genus, sort(unique(genus)))
zl <- tolower(colnames(Z)); groups_z <- rep(4L, ncol(Z))
groups_z[grepl("^prot$|protein|^ep$|%ep|^pc$|p:c", zl)] <- 1L
groups_z[grepl("carb|sugar|starch|fibre|fiber|^ec$|%ec", zl)] <- 2L
groups_z[grepl("^fat$|lipid|satur|mono|poly|chol|^ef$|%ef", zl)] <- 3L
standardize <- function(M) { s <- apply(M, 2, sd); s[s == 0] <- 1; scale(M, TRUE, s)[, , drop = FALSE] }
stopifnot(target %in% colnames(X), modifiers %in% colnames(Z))

fit_at <- function(m, X, Z, y, lambda) switch(m,
                                              SGPL = SGPL_fit(X, Z, y, family = "binomial", lambda = lambda, alpha = alpha,
                                                              groups_x = groups_x, groups_z = groups_z, max_iter_out = 5000,
                                                              max_iter_in = 100, verbose = FALSE, zlinear = FALSE),
                                              PL  = PL_logit_fit(X, Z, y, lambda, alpha, zlinear = FALSE),
                                              GPL = GPL_logit_fit(X, Z, y, lambda, alpha, groups_x, groups_z, zlinear = FALSE))
n_int <- function(Theta) sum(abs(Theta) > cutoff)

## ---- lambda values -----------------------------------------------------------
Xs <- standardize(X); Zs <- standardize(Z)
cv <- read.csv("PD_part1_cv_without_theta0.csv")   # from PD_logistic_comparison.R
lam_min <- with(cv[cv$rule == "lambda_min", ], setNames(lambda, method))
## Matched lambda: PL and GPL select about as many interactions as SGPL
goal <- n_int(fit_at("SGPL", Xs, Zs, y, lam_min[["SGPL"]])$Theta)
grid <- exp(seq(log(0.14), log(0.04), length.out = 60))
matched <- sapply(c(PL = "PL", GPL = "GPL"), function(m) {
  path <- pl_gpl_logit_path(Xs, Zs, y, m, grid, alpha, groups_x, groups_z, zlinear = FALSE)
  k <- apply(path$Theta, 3, n_int); i <- which.min(abs(k - goal))
  cat(m, "matched lambda", signif(path$lambda_seq[i], 4), "gives", k[i], "interactions; SGPL has", goal, "\n")
  path$lambda_seq[i]
})
runs <- data.frame(method = c("SGPL", "PL", "GPL", "PL", "GPL"),
                   lambda_type = c("lambda_min", "lambda_min", "lambda_min", "matched", "matched"),
                   lambda = c(lam_min[c("SGPL", "PL", "GPL")], matched[c("PL", "GPL")]))

## ---- Subsampling ---------------------------------------------------------------
set.seed(2026)
count <- replicate(nrow(runs), matrix(0, ncol(Z), ncol(X), dimnames = list(colnames(Z), colnames(X))),
                   simplify = FALSE)
count_b <- replicate(nrow(runs), setNames(numeric(ncol(X)), colnames(X)), simplify = FALSE)
for (b in seq_len(n_sub)) {
  id <- c(sample(which(y == 1), floor(0.8 * sum(y == 1))), sample(which(y == 0), floor(0.8 * sum(y == 0))))
  Xb <- standardize(X[id, ]); Zb <- standardize(Z[id, ])
  for (r in seq_len(nrow(runs))) {
    f <- fit_at(runs$method[r], Xb, Zb, y[id], runs$lambda[r])
    count[[r]] <- count[[r]] + (abs(f$Theta) > cutoff)
    count_b[[r]] <- count_b[[r]] + (abs(as.numeric(f$beta)) > cutoff)
  }
  if (b %% 20 == 0) message(b, " of ", n_sub, " subsamples done")
}
freq <- lapply(count, function(m) m / n_sub)
freq_b <- lapply(count_b, function(v) v / n_sub)

out <- cbind(runs, t(sapply(freq, function(f) {
  rk <- rank(-f, ties.method = "min"); dim(rk) <- dim(f); dimnames(rk) <- dimnames(f)
  c(freq = f[modifiers, target], rank = rk[modifiers, target], mean_n_interactions = sum(f))
})),
t(sapply(freq_b, function(f) {
  c(freq.beta = f[[target]], rank.beta = rank(-f, ties.method = "min")[[target]],
    mean_n_main = sum(f))
})))
cat("Main effect: rank among", ncol(X), "main effects\n")
cat("\nSelection frequency of", target, "interactions (rank among", length(freq[[1]]), ")\n")
print(out, digits = 3, row.names = FALSE)
write.csv(out, "PD_stability.csv", row.names = FALSE)
