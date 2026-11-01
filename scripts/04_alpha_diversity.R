#!/usr/bin/env Rscript
# =============================================================================
# Step:     04_alpha_diversity.R
# Purpose:  Alpha diversity (observed ASVs, Shannon, Faith's PD) averaged over repeated rarefaction; linear models
#           of the cecal samples (week + farm) with Tukey contrasts; descriptive summary of the other samples.
# Input:    results/03_filter_tree/ps.rds
# Output:   results/04_alpha_diversity/ (alpha_per_sample.tsv, anova_cecum.tsv, model_checks.tsv, tukey_cecum.tsv,
#           letters_cecum.tsv, environment_summary.tsv)
# Usage:    Rscript scripts/04_alpha_diversity.R [threads]
# =============================================================================
suppressPackageStartupMessages({
  library(phyloseq); library(vegan); library(picante); library(emmeans); library(multcomp); library(parallel)
})
setwd(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), ".."))

args <- commandArgs(trailingOnly = TRUE)
THREADS <- if (length(args) >= 1) as.integer(args[1]) else 16
OUT <- "results/04_alpha_diversity"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

SEED <- 20261028
ITER <- 100
ALPHA <- 0.05
METRICS <- c("Observed", "Shannon", "FaithPD")

ps <- readRDS("results/03_filter_tree/ps.rds")
otu <- as(otu_table(ps), "matrix")
meta <- data.frame(sample_data(ps))
tree <- phy_tree(ps)
DEPTH <- min(rowSums(otu))  # rarefaction depth = minimum sample depth (22,110 reads): no sample is discarded

# 1. Repeated rarefaction: one seed per iteration, so results do not depend on the number of threads
one_iter <- function(i) {
  set.seed(SEED + i)
  r <- rrarefy(otu, DEPTH)
  cbind(Observed = rowSums(r > 0), Shannon = diversity(r),
        FaithPD = pd(r, tree, include.root = TRUE)$PD)
}
iters <- mclapply(seq_len(ITER), one_iter, mc.cores = THREADS)
stopifnot(!vapply(iters, inherits, TRUE, "try-error"))
arr <- simplify2array(iters)  # samples × metrics × iterations
alpha <- data.frame(sample_id = rownames(otu), meta[rownames(otu), ],
                    apply(arr, 1:2, mean), check.names = FALSE)
sds <- apply(arr, 1:2, sd); colnames(sds) <- paste0(colnames(sds), "_sd")
alpha <- cbind(alpha, sds, reads = rowSums(otu))
write.table(alpha, file.path(OUT, "alpha_per_sample.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# 2. Cecal samples: lm(metric ~ week * farm), additive model if the interaction is not significant.
#    Balanced design (5 hens × week × farm): sequential sums of squares equal type II.
dunn_bh <- function(y, g) {  # Dunn's test with tie correction, BH-adjusted p
  r <- rank(y); N <- length(y); n <- tapply(r, g, length); m <- tapply(r, g, mean)
  t <- table(r); C <- sum(t^3 - t) / (12 * (N - 1))
  pr <- combn(levels(g), 2)
  z <- (m[pr[1, ]] - m[pr[2, ]]) / sqrt((N * (N + 1) / 12 - C) * (1 / n[pr[1, ]] + 1 / n[pr[2, ]]))
  data.frame(contrast = paste(pr[1, ], "-", pr[2, ]), z = z, p = 2 * pnorm(-abs(z)),
             p_adjusted = p.adjust(2 * pnorm(-abs(z)), "BH"))
}
cecum <- subset(alpha, source == "cecum")
cecum$week <- factor(cecum$week, levels = c("W6", "W12", "W18", "W32"))
cecum$farm <- factor(cecum$farm)
models <- list(); contrasts <- list(); letters_tab <- list(); checks <- list()
for (m in METRICS) {
  f_int <- lm(reformulate("week * farm", m), cecum)
  p_int <- anova(f_int)["week:farm", "Pr(>F)"]
  fit <- if (p_int < ALPHA) f_int else lm(reformulate("week + farm", m), cecum)
  sw <- shapiro.test(residuals(fit))$p.value
  bt <- bartlett.test(residuals(fit), interaction(cecum$week, cecum$farm))$p.value
  checks[[m]] <- data.frame(metric = m, model = deparse(formula(fit)), p_interaction = p_int,
                            shapiro_p = sw, bartlett_p = bt)
  a <- as.data.frame(anova(fit))
  a$partial_eta2 <- a$`Sum Sq` / (a$`Sum Sq` + a["Residuals", "Sum Sq"])
  a$partial_eta2[rownames(a) == "Residuals"] <- NA
  models[[m]] <- data.frame(metric = m, term = rownames(a), a, R2 = summary(fit)$r.squared,
                            check.names = FALSE)
  em <- if (p_int < ALPHA) emmeans(fit, ~ week | farm) else emmeans(fit, ~ week)
  contrasts[[m]] <- data.frame(metric = m, test = "Tukey (emmeans)",
                               as.data.frame(pairs(em, adjust = "tukey")))
  letters_tab[[m]] <- data.frame(metric = m, as.data.frame(cld(em, Letters = letters, adjust = "tukey")))
  if (sw < ALPHA) {  # non-normal residuals: Kruskal-Wallis + Dunn as confirmation
    kw <- kruskal.test(reformulate("week", m), cecum)
    contrasts[[paste0(m, "_dunn")]] <- data.frame(metric = m, test = "Dunn (BH)",
                                                  kruskal_p = kw$p.value, dunn_bh(cecum[[m]], cecum$week))
  }
}
write_tab <- function(x, file) {
  x <- do.call(rbind, lapply(x, function(d) { d[] <- lapply(d, function(v) if (is.numeric(v)) signif(v, 4) else v); d }))
  write.table(x, file.path(OUT, file), sep = "\t", quote = FALSE, row.names = FALSE)
}
write_tab(checks, "model_checks.tsv")
write_tab(models, "anova_cecum.tsv")
is_dunn <- grepl("_dunn$", names(contrasts))
write_tab(contrasts[!is_dunn], "tukey_cecum.tsv")
if (any(is_dunn)) write_tab(contrasts[is_dunn], "dunn_cecum.tsv")
write_tab(lapply(letters_tab, function(d) d[c("metric", intersect(c("week", "farm"), names(d)), ".group")]),
          "letters_cecum.tsv")

# 3. Cloacal swabs and environment: descriptive only (n = 1–3 per sample type)
env <- subset(alpha, source != "cecum")
env_summary <- do.call(rbind, lapply(split(env, env$sample_type), function(d) data.frame(
  sample_type = d$sample_type[1], n = nrow(d),
  t(sapply(METRICS, function(m) sprintf("%.1f ± %.1f", mean(d[[m]]), sd(d[[m]])))))))
write.table(env_summary, file.path(OUT, "environment_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
