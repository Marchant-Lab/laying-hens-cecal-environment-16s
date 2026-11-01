#!/usr/bin/env Rscript
# =============================================================================
# Step:     07_shared_asvs.R
# Purpose:  ASVs with identical sequences shared among cecal content, cloacal swabs and environmental compartments:
#           proportions of ASVs and reads shared, and where each shared ASV is more abundant.
# Input:    results/03_filter_tree/ps.rds
# Output:   results/07_shared_asvs/ (shared_asvs_cecum_environment.tsv, by_compartment_*.tsv, by_hen_*.tsv,
#           reads_by_category.tsv)
# Usage:    Rscript scripts/07_shared_asvs.R [threads]
# =============================================================================
suppressPackageStartupMessages({ library(phyloseq); library(vegan); library(parallel) })
setwd(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), ".."))

args <- commandArgs(trailingOnly = TRUE)
THREADS <- if (length(args) >= 1) as.integer(args[1]) else 16
OUT <- "results/07_shared_asvs"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

SEED <- 20261028      # same seeds as steps 04–05
ITER <- 100
FRAC_DET <- 0.5       # present in a sample if detected in ≥ 50% of the rarefactions
MIN_SENS <- 2         # sensitivity analysis: ≥ 2 reads without rarefaction
LOG2_CUT <- 1         # |log2(cecum / environment)| > 1 → more abundant in one of them (does not imply origin)
CONTAMINANTS <- c("Achromobacter", "Bradyrhizobium", "Burkholderia", "Cupriavidus", "Cutibacterium", "Delftia",
                  "Herbaspirillum", "Mesorhizobium", "Methylobacterium", "Methylorubrum", "Ralstonia",
                  "Sphingomonas", "Stenotrophomonas")  # common reagent contaminants (Salter et al. 2014)

ps <- readRDS("results/03_filter_tree/ps.rds")
otu <- as(otu_table(ps), "matrix")
meta <- data.frame(sample_data(ps))[rownames(otu), ]
tax <- as.data.frame(as(tax_table(ps), "matrix"))
DEPTH <- min(rowSums(otu))
rel <- otu / rowSums(otu)  # relative abundance without rarefaction (for % of reads)

COMPART <- c(cloacal_swab = "Cloacal swab", litter = "Litter", feeder_surface = "Feeder", nest_surface = "Nest",
             nipple_drinker_surface = "Water system", water_pipe_surface = "Water system")
meta$group <- ifelse(meta$source == "cecum", paste("Cecum", sub("W", "week ", meta$week)), COMPART[meta$sample_type])
CECUM <- paste("Cecum week", c(6, 12, 18, 32))
ENV <- c("Litter", "Feeder", "Nest", "Water system")
GROUPS <- c(CECUM, "Cloacal swab", ENV)
stopifnot(setequal(unique(meta$group), GROUPS))

# 1. Presence per sample: repeated rarefaction (main analysis) and ≥ 2 reads without rarefaction (sensitivity)
det <- Reduce(`+`, mclapply(seq_len(ITER), function(i) {
  set.seed(SEED + i)
  rrarefy(otu, DEPTH) > 0
}, mc.cores = THREADS)) / ITER
presence <- list(rarefaction = det >= FRAC_DET, no_rarefaction = otu >= MIN_SENS)

analyse <- function(pres) {
  pres <- pres[, colSums(pres) > 0]
  pg <- sapply(GROUPS, function(g) colSums(pres[meta$group == g, , drop = FALSE]) > 0)  # ASVs × groups
  in_cecum <- rowSums(pg[, CECUM]) > 0
  # Per compartment: % of its ASVs and of its reads that are also in the cecum (any week)
  by_comp <- do.call(rbind, lapply(c("Cloacal swab", ENV), function(g) {
    ids <- rownames(meta)[meta$group == g]
    asv_g <- rownames(pg)[pg[, g]]
    reads <- sapply(ids, function(s) 100 * sum(rel[s, intersect(colnames(pres)[pres[s, ]], names(which(in_cecum)))]))
    data.frame(compartment = g, n_samples = length(ids), asvs = length(asv_g),
               shared_with_cecum = sum(in_cecum[asv_g]), pct_asvs = 100 * mean(in_cecum[asv_g]),
               pct_reads_mean = mean(reads), pct_reads_sd = sd(reads),
               t(sapply(setNames(CECUM, paste0("shared_", sub("Cecum week ", "W", CECUM))),
                        function(w) sum(pg[asv_g, w]))), check.names = FALSE)
  }))
  # Per hen: % of its ASVs and of its reads in ASVs present in each compartment
  hens <- rownames(meta)[meta$source == "cecum"]
  by_hen <- do.call(rbind, lapply(hens, function(s) {
    a <- colnames(pres)[pres[s, ]]
    do.call(rbind, lapply(c("Cloacal swab", ENV, "Any environment"), function(g) {
      in_g <- if (g == "Any environment") rowSums(pg[a, ENV]) > 0 else pg[a, g]
      data.frame(sample_id = s, week = meta[s, "week"], farm = meta[s, "farm"], compartment = g,
                 pct_asvs = 100 * mean(in_g), pct_reads = 100 * sum(rel[s, a[in_g]]))
    }))
  }))
  list(pres = pres, pg = pg, by_comp = by_comp, by_hen = by_hen)
}
res <- lapply(presence, analyse)

write_tab <- function(x, file) {
  x[] <- lapply(x, function(v) if (is.numeric(v)) signif(v, 4) else v)
  write.table(x, file.path(OUT, file), sep = "\t", quote = FALSE, row.names = FALSE)
}
summarise_hens <- function(ph) {
  ph$week <- factor(ph$week, c("W6", "W12", "W18", "W32"))
  do.call(rbind, lapply(split(ph, list(ph$compartment, ph$week), drop = TRUE), function(d) data.frame(
    compartment = d$compartment[1], week = d$week[1], n = nrow(d),
    pct_asvs_mean = mean(d$pct_asvs), pct_asvs_sd = sd(d$pct_asvs),
    pct_reads_mean = mean(d$pct_reads), pct_reads_sd = sd(d$pct_reads))))
}
for (v in names(res)) {
  write_tab(res[[v]]$by_comp, sprintf("by_compartment_%s.tsv", v))
  write_tab(res[[v]]$by_hen, sprintf("by_hen_%s.tsv", v))
  sh <- summarise_hens(res[[v]]$by_hen)
  write_tab(sh[order(sh$compartment, sh$week), ], sprintf("by_hen_summary_%s.tsv", v))
}

# 2. ASVs shared between cecum and environment (main analysis): where they are more abundant, taxonomy and possible
#    reagent contaminants. Many gut taxa (Lactobacillus, Enterococcus, Escherichia) are more abundant in the
#    environment because of fecal input: the category describes abundance, not origin.
r <- res$rarefaction
in_cecum <- rowSums(r$pg[, CECUM]) > 0; in_env <- rowSums(r$pg[, ENV]) > 0
shared <- names(which(in_cecum & in_env))
env_ids <- rownames(meta)[meta$group %in% ENV]; cecum_ids <- rownames(meta)[meta$source == "cecum"]
m_cecum <- colMeans(rel[cecum_ids, shared]); m_env <- colMeans(rel[env_ids, shared])
l2 <- log2((m_cecum + 1e-6) / (m_env + 1e-6))
shared_tab <- data.frame(asv = shared, tax[shared, c("Phylum", "Class", "Order", "Family", "Genus")],
                         r$pg[shared, GROUPS], pct_mean_cecum = 100 * m_cecum, pct_mean_environment = 100 * m_env,
                         log2_cecum_environment = l2,
                         more_abundant_in = ifelse(l2 > LOG2_CUT, "More abundant in cecum",
                                            ifelse(l2 < -LOG2_CUT, "More abundant in environment", "Similar")),
                         possible_contaminant = !is.na(tax[shared, "Genus"]) & tax[shared, "Genus"] %in% CONTAMINANTS,
                         sequence = as.character(refseq(ps)[shared]), check.names = FALSE)
shared_tab <- shared_tab[order(-shared_tab$pct_mean_cecum), ]
write_tab(shared_tab, "shared_asvs_cecum_environment.tsv")

# Reads of each compartment according to where the ASVs shared with the cecum are more abundant
where <- setNames(shared_tab$more_abundant_in, shared_tab$asv)
reads_where <- do.call(rbind, lapply(c("Cloacal swab", ENV), function(g) {
  ids <- rownames(meta)[meta$group == g]
  do.call(rbind, lapply(ids, function(s) {
    a <- colnames(r$pres)[r$pres[s, ]]
    o <- ifelse(a %in% names(where), where[a], "Not shared with cecum")
    o[a %in% names(which(in_cecum)) & !(a %in% names(where))] <- "Shared with cecum, not with environment"
    data.frame(compartment = g, sample_id = s, category = o, pct = 100 * rel[s, a])
  }))
}))
reads_where <- aggregate(pct ~ compartment + category, reads_where, sum)
n_samples <- table(meta$group)
reads_where$pct <- reads_where$pct / as.numeric(n_samples[reads_where$compartment])  # mean per sample
write_tab(reads_where, "reads_by_category.tsv")
