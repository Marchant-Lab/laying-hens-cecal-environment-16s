#!/usr/bin/env Rscript
# =============================================================================
# Step:     08_text_numbers.R
# Purpose:  Sequencing and composition numbers reported in the text: read counts, ASVs, read retention, number of
#           phyla and mean ± SD relative abundance of each phylum per week (cecum) and per sample type.
# Input:    results/01_trim_primers/summary.tsv; results/02_dada2_asvs/read_tracking.tsv; results/03_filter_tree/ps.rds
# Output:   results/08_text_numbers/ (text_numbers.tsv, phyla_summary.tsv)
# Usage:    Rscript scripts/08_text_numbers.R
# =============================================================================
suppressPackageStartupMessages(library(phyloseq))
setwd(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), ".."))

OUT <- "results/08_text_numbers"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

ps <- readRDS("results/03_filter_tree/ps.rds")
meta <- data.frame(sample_data(ps))
numbers <- list()
num <- function(key, value, source) numbers[[length(numbers) + 1]] <<- data.frame(key, value = as.character(value), source)

# 1. Sequencing numbers (DADA2 read tracking and ASV filtering)
trk <- read.delim("results/02_dada2_asvs/read_tracking.tsv")
num("raw_read_pairs", sum(read.delim("results/01_trim_primers/summary.tsv")$pairs_in), "01 summary.tsv")
num("pairs_after_cutadapt", sum(trk$input), "02 read_tracking.tsv")
num("final_reads_nonchimeric", sum(trk$nonchim), "02 read_tracking.tsv")
num("reads_after_ASV_filtering", sum(sample_sums(ps)), "03 ps.rds")
num("final_asvs", ntaxa(ps), "03 ps.rds")
num("depth_min_median_max", paste(range(sample_sums(ps))[1], median(sample_sums(ps)), max(sample_sums(ps)), sep = " / "), "03 ps.rds")
for (s in c("cecum", "environment", "cloaca")) {
  x <- trk$pct_final[trk$sample_id %in% rownames(meta)[meta$source == s]]
  num(paste0("retention_pct_", s, "_mean_min_max"), sprintf("%.1f / %.1f / %.1f", mean(x), min(x), max(x)), "02 read_tracking.tsv")
}

# 2. Phyla: relative abundance per sample → mean ± SD per week (cecum) and per sample type
phy <- tax_glom(ps, "Phylum", NArm = FALSE)
m <- as(otu_table(phy), "matrix"); rf <- 100 * m / rowSums(m)
fl <- as(tax_table(phy), "matrix")[, "Phylum"]; colnames(rf) <- ifelse(is.na(fl), "Unassigned", fl)
num("phyla_total", sum(colnames(rf) != "Unassigned"), "03 ps.rds (tax_glom Phylum)")
num("phyla_in_cecum", sum(colSums(rf[meta$source == "cecum", ] > 0) > 0 & colnames(rf) != "Unassigned"), "03 ps.rds")
group <- ifelse(meta$source == "cecum", paste("Cecum", sub("W", "week ", meta$week)), meta$sample_type)
phyla_summary <- do.call(rbind, lapply(unique(group), function(g) {
  x <- rf[group == g, , drop = FALSE]
  data.frame(group = g, n = nrow(x), phylum = colnames(x), mean = colMeans(x), sd = apply(x, 2, sd))
}))
cecum_all <- rf[meta$source == "cecum", ]
phyla_summary <- rbind(phyla_summary, data.frame(group = "Cecum (all weeks)", n = nrow(cecum_all), phylum = colnames(rf),
                                                 mean = colMeans(cecum_all), sd = apply(cecum_all, 2, sd)))
phyla_summary <- phyla_summary[order(phyla_summary$group, -phyla_summary$mean), ]
for (f in c("Bacteroidota", "Bacillota")) for (g in c("Cecum (all weeks)", paste("Cecum week", c(6, 32)))) {
  r <- phyla_summary[phyla_summary$group == g & phyla_summary$phylum == f, ]
  num(sprintf("pct_%s_%s", f, gsub(" ", "_", g)), sprintf("%.1f ± %.1f", r$mean, r$sd), "08 phyla_summary.tsv")
}

write.table(phyla_summary, file.path(OUT, "phyla_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, numbers), file.path(OUT, "text_numbers.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
