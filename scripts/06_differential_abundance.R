#!/usr/bin/env Rscript
# =============================================================================
# Step:     06_differential_abundance.R
# Purpose:  Differential abundance of cecal genera among weeks: consensus of MaAsLin 3, ANCOM-BC2 and ALDEx2
#           (q < 0.05 in at least two of the three methods).
# Input:    results/03_filter_tree/ps.rds
# Output:   results/06_differential_abundance/ (differential_abundance_consensus.tsv, genera_tested.tsv,
#           ancombc2_pairwise.tsv, maaslin3/)
# Usage:    Rscript scripts/06_differential_abundance.R [threads]
# =============================================================================
suppressPackageStartupMessages({ library(phyloseq); library(maaslin3); library(ANCOMBC); library(ALDEx2) })
setwd(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), ".."))

args <- commandArgs(trailingOnly = TRUE)
THREADS <- if (length(args) >= 1) as.integer(args[1]) else 16
OUT <- "results/06_differential_abundance"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

SEED <- 20261028
MC <- 128      # ALDEx2 Monte Carlo instances
PREV <- 0.10   # minimum prevalence of a genus among cecal samples
Q <- 0.05
set.seed(SEED)

# 1. Cecal genera (raw counts, no rarefaction) with prevalence ≥ 10%; the same table enters the three methods
ps <- readRDS("results/03_filter_tree/ps.rds")
ps <- prune_samples(sample_data(ps)$source == "cecum", ps)
ps <- prune_taxa(taxa_sums(ps) > 0, ps)
gen <- tax_glom(ps, "Genus", NArm = FALSE)
tx <- as.data.frame(as(tax_table(gen), "matrix"))
ranks <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus")
lab <- apply(tx[ranks], 1, function(r) {  # genus, or "Unclassified <lowest known rank>"
  k <- max(which(!is.na(r)))
  if (ranks[k] == "Genus") r[k] else paste("Unclassified", r[k])
})
lab <- make.unique(lab, sep = " ")
taxa_names(gen) <- lab
cnt <- as(otu_table(gen), "matrix")  # samples × genera
prev <- colMeans(cnt > 0)
cnt <- cnt[, prev >= PREV]
meta <- data.frame(sample_data(gen))[rownames(cnt), c("week", "farm")]
meta$week <- factor(meta$week, levels = c("W6", "W12", "W18", "W32"))
meta$farm <- factor(meta$farm)
tx <- tx[match(colnames(cnt), lab), ranks]; rownames(tx) <- colnames(cnt)
write.table(data.frame(genus = colnames(cnt), tx, prevalence = round(prev[colnames(cnt)], 3)),
            file.path(OUT, "genera_tested.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# 2. MaAsLin 3: group test for week, adjusted for farm. A genus counts if qval_joint (abundance or prevalence) < Q.
ma <- maaslin3(input_data = as.data.frame(cnt), input_metadata = meta, output = file.path(OUT, "maaslin3"),
               formula = "~ group(week) + farm", min_prevalence = 0, normalization = "TSS", transform = "LOG",
               plot_summary_plot = FALSE, plot_associations = FALSE, cores = THREADS, verbosity = "WARN")
mr <- rbind(ma$fit_data_abundance$results, ma$fit_data_prevalence$results)
mr <- subset(mr, metadata == "week" & is.na(error))
res_ma <- do.call(rbind, lapply(split(mr, mr$feature), function(d) data.frame(
  genus = d$feature[1],
  maaslin3_q_abundance = min(d$qval_individual[d$model == "abundance"], NA, na.rm = TRUE),
  maaslin3_q_prevalence = min(d$qval_individual[d$model == "prevalence"], NA, na.rm = TRUE),
  maaslin3_q = min(d$qval_joint, na.rm = TRUE))))

# 3. ANCOM-BC2: global test of week (~ week + farm), with sensitivity analysis to the pseudo-count.
#    A genus counts if it is differentially abundant and passes the sensitivity analysis (diff_robust_abn).
#    Structural zeros only when a genus is absent from all samples of a week (neg_lb = FALSE, n = 10 per group);
#    those genera are not included in the global test and count as non-significant in ANCOM-BC2 (conservative).
an <- ancombc2(data = t(cnt), taxa_are_rows = TRUE, meta_data = meta, fix_formula = "week + farm", group = "week", p_adj_method = "BH",
               prv_cut = 0, lib_cut = 0, struc_zero = TRUE, neg_lb = FALSE, alpha = Q, global = TRUE,
               pairwise = TRUE, pseudo_sens = TRUE, n_cl = THREADS, verbose = FALSE)
g <- an$res_global
res_an <- data.frame(genus = g$taxon, ancombc2_W = g$W, ancombc2_q = g$q_val, ancombc2_sig = g$diff_robust_abn)
z <- an$zero_ind
z <- data.frame(genus = z$taxon, ancombc2_absent_in = apply(z[-1], 1, function(v)
  paste(sub(".*= (W[0-9]+)\\)", "\\1", names(z)[-1][v]), collapse = ",")))
res_an <- merge(res_an, z, by = "genus", all = TRUE)
write.table(an$res_pair, file.path(OUT, "ancombc2_pairwise.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# 4. ALDEx2: CLR (denominator "all") + F test per Monte Carlo instance: ~ week + farm versus ~ farm.
#    Expected p (mean over instances) and expected BH (mean of the per-instance BH values), as in aldex.kw.
cl <- aldex.clr(t(cnt), conds = as.character(meta$week), mc.samples = MC, denom = "all", verbose = FALSE)
inst <- getMonteCarloInstances(cl)  # list per sample: genera × instances
X1 <- model.matrix(~ week + farm, meta); X0 <- model.matrix(~ farm, meta)
rss <- function(X, Y) colSums(qr.resid(qr(X), Y)^2)
pmc <- sapply(seq_len(MC), function(k) {
  Y <- t(sapply(inst[rownames(meta)], function(m) m[, k]))  # samples × genera
  r1 <- rss(X1, Y); r0 <- rss(X0, Y)
  df1 <- ncol(X1) - ncol(X0); df2 <- nrow(X1) - ncol(X1)
  pf((r0 - r1) / df1 / (r1 / df2), df1, df2, lower.tail = FALSE)
})
res_al <- data.frame(genus = rownames(pmc), aldex2_p = rowMeans(pmc),
                     aldex2_q = rowMeans(apply(pmc, 2, p.adjust, "BH")))

# 5. Consensus (≥ 2 of 3) + mean relative abundance per week (descriptive)
rel <- 100 * cnt / rowSums(otu_table(ps))[rownames(cnt)]
means <- sapply(split(as.data.frame(rel), meta$week), colMeans)
colnames(means) <- paste0("mean_pct_", colnames(means))
res <- Reduce(function(a, b) merge(a, b, by = "genus", all = TRUE), list(
  data.frame(genus = colnames(cnt), tx[colnames(cnt), ], prevalence = prev[colnames(cnt)]), res_ma, res_an, res_al))
res$sig_maaslin3 <- !is.na(res$maaslin3_q) & res$maaslin3_q < Q
res$sig_ancombc2 <- !is.na(res$ancombc2_sig) & res$ancombc2_sig
res$sig_aldex2 <- !is.na(res$aldex2_q) & res$aldex2_q < Q
res$n_methods <- res$sig_maaslin3 + res$sig_ancombc2 + res$sig_aldex2
res$consensus <- res$n_methods >= 2
res <- cbind(res, means[res$genus, ])
res$week_max <- sub("mean_pct_", "", colnames(means)[apply(means[res$genus, ], 1, which.max)])
res <- res[order(-res$consensus, -res$n_methods, res$aldex2_q), ]
num <- vapply(res, is.numeric, TRUE)
res[num] <- lapply(res[num], signif, 4)
write.table(res, file.path(OUT, "differential_abundance_consensus.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
