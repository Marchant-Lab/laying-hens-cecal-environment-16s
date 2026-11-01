#!/usr/bin/env Rscript
# =============================================================================
# Step:     05_beta_diversity.R
# Purpose:  Beta diversity (weighted/unweighted UniFrac, Bray-Curtis) averaged over repeated rarefaction;
#           PERMANOVA, dispersion tests and pairwise PERMANOVA for the cecal samples; exploratory PERMANOVA for the
#           other samples.
# Input:    results/03_filter_tree/ps.rds
# Output:   results/05_beta_diversity/ (distances.rds, permanova_cecum.tsv, betadisper_cecum.tsv,
#           permanova_pairwise_cecum.tsv, permanova_environment_exploratory.tsv)
# Usage:    Rscript scripts/05_beta_diversity.R [threads]
# =============================================================================
suppressPackageStartupMessages({ library(phyloseq); library(vegan); library(parallel) })
setwd(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), ".."))

args <- commandArgs(trailingOnly = TRUE)
THREADS <- if (length(args) >= 1) as.integer(args[1]) else 16
OUT <- "results/05_beta_diversity"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

SEED <- 20261028
ITER <- 100
PERM <- 9999
DIST <- c(wunifrac = "Weighted UniFrac", unifrac = "Unweighted UniFrac", bray = "Bray-Curtis")

ps <- readRDS("results/03_filter_tree/ps.rds")
otu <- as(otu_table(ps), "matrix")
meta <- data.frame(sample_data(ps))[rownames(otu), ]
meta$week <- factor(meta$week, levels = c("W6", "W12", "W18", "W32"))
meta$farm <- factor(meta$farm)
tree <- phy_tree(ps)
DEPTH <- min(rowSums(otu))

# 1. Distances averaged over repeated rarefactions (same seeds as step 04)
one_iter <- function(i) {
  set.seed(SEED + i)
  r <- rrarefy(otu, DEPTH)
  p <- phyloseq(otu_table(r, taxa_are_rows = FALSE), tree)
  list(wunifrac = as.matrix(UniFrac(p, weighted = TRUE)),
       unifrac = as.matrix(UniFrac(p, weighted = FALSE)),
       bray = as.matrix(vegdist(r, "bray")))
}
iters <- mclapply(seq_len(ITER), one_iter, mc.cores = THREADS)
stopifnot(!vapply(iters, inherits, TRUE, "try-error"))
dists <- lapply(setNames(names(DIST), names(DIST)), function(d)
  as.dist(Reduce(`+`, lapply(iters, `[[`, d)) / ITER))
saveRDS(dists, file.path(OUT, "distances.rds"))

# 2. Cecum: PERMANOVA (~ week + farm, marginal), betadisper and pairwise PERMANOVA between weeks (BH)
cec <- rownames(meta)[meta$source == "cecum"]
mc <- droplevels(meta[cec, ])
sub_d <- function(d, ids) as.dist(as.matrix(d)[ids, ids])
permanova <- list(); dispersion <- list(); pairwise <- list()
for (d in names(DIST)) {
  dc <- sub_d(dists[[d]], cec)
  set.seed(SEED)
  a <- as.data.frame(adonis2(dc ~ week + farm, data = mc, by = "margin", permutations = PERM))
  permanova[[d]] <- data.frame(distance = DIST[[d]], term = rownames(a), a, check.names = FALSE)
  for (f in c("week", "farm")) {
    set.seed(SEED)
    bd <- permutest(betadisper(dc, mc[[f]]), permutations = PERM)$tab
    dispersion[[paste(d, f)]] <- data.frame(distance = DIST[[d]], factor = f, F = bd$F[1],
                                            p = bd$`Pr(>F)`[1])
  }
  pairs_w <- combn(levels(mc$week), 2)
  pw <- do.call(rbind, lapply(seq_len(ncol(pairs_w)), function(j) {
    ids <- rownames(mc)[mc$week %in% pairs_w[, j]]
    set.seed(SEED)
    a <- adonis2(sub_d(dc, ids) ~ week + farm, data = droplevels(mc[ids, ]), by = "margin", permutations = PERM)
    data.frame(distance = DIST[[d]], contrast = paste(pairs_w[, j], collapse = " vs "),
               R2 = a["week", "R2"], F = a["week", "F"], p = a["week", "Pr(>F)"])
  }))
  pw$p_BH <- p.adjust(pw$p, "BH")
  pairwise[[d]] <- pw
}
write_tab <- function(x, file) {
  x <- do.call(rbind, x); rownames(x) <- NULL
  x[] <- lapply(x, function(v) if (is.numeric(v)) signif(v, 4) else v)
  write.table(x, file.path(OUT, file), sep = "\t", quote = FALSE, row.names = FALSE)
}
write_tab(permanova, "permanova_cecum.tsv")
write_tab(dispersion, "betadisper_cecum.tsv")
write_tab(pairwise, "permanova_pairwise_cecum.tsv")

# 3. Cloacal swabs + environment (13 samples): global PERMANOVA by sample type, exploratory only (n = 1–3 per type)
env <- rownames(meta)[meta$source != "cecum"]
me <- droplevels(meta[env, ])
perm_env <- lapply(names(DIST), function(d) {
  set.seed(SEED)
  a <- adonis2(sub_d(dists[[d]], env) ~ sample_type, data = me, permutations = PERM)
  data.frame(distance = DIST[[d]], R2 = a["Model", "R2"], F = a["Model", "F"], p = a["Model", "Pr(>F)"])
})
write_tab(perm_env, "permanova_environment_exploratory.tsv")
