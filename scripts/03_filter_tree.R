#!/usr/bin/env Rscript
# =============================================================================
# Step:     03_filter_tree.R
# Purpose:  Remove non-prokaryotic, chloroplast, mitochondrial and off-length ASVs; build the ASV tree
#           (MAFFT + FastTree, midpoint root) and the phyloseq object used by all downstream steps.
# Input:    results/02_dada2_asvs/{seqtab_nochim,taxa}.rds; metadata/samples.tsv
# Output:   results/03_filter_tree/ (ps.rds, filter_summary.tsv, ASVs_filtered.fa, tree.nwk)
# Usage:    Rscript scripts/03_filter_tree.R [threads]
# =============================================================================
suppressPackageStartupMessages({ library(phyloseq); library(Biostrings); library(phangorn) })
setwd(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), ".."))

args <- commandArgs(trailingOnly = TRUE)
THREADS <- if (length(args) >= 1) as.integer(args[1]) else 16
OUT <- "results/03_filter_tree"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

LENGTH <- c(380, 460)  # expected V3-V4 amplicon length after primer removal (bp)

seqtab <- readRDS("results/02_dada2_asvs/seqtab_nochim.rds")
taxa <- readRDS("results/02_dada2_asvs/taxa.rds")
meta <- read.delim("metadata/samples.tsv", row.names = 1)
stopifnot(setequal(rownames(seqtab), rownames(meta)))

# 1. Filters: each ASV is assigned the first reason for exclusion
len <- nchar(colnames(seqtab))
reason <- with(as.data.frame(taxa), ifelse(
  is.na(Kingdom) | Kingdom == "Eukaryota", "not_prokaryote",
  ifelse(!is.na(Order) & Order == "Chloroplast", "chloroplast",
  ifelse(!is.na(Family) & Family == "Mitochondria", "mitochondria",
  ifelse(len < LENGTH[1] | len > LENGTH[2], "off_length", "retained")))))
summary_tab <- data.frame(reason = names(table(reason)),
                          asvs = as.integer(table(reason)),
                          reads = as.numeric(tapply(colSums(seqtab), reason, sum)))
summary_tab$pct_reads <- round(100 * summary_tab$reads / sum(seqtab), 2)
write.table(summary_tab, file.path(OUT, "filter_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

keep <- reason == "retained"
seqtab <- seqtab[, keep]; taxa <- taxa[keep, ]
asv <- sprintf("ASV_%04d", seq_len(ncol(seqtab)))
seqs <- DNAStringSet(setNames(colnames(seqtab), asv))
colnames(seqtab) <- asv; rownames(taxa) <- asv

# 2. Tree: MAFFT alignment + FastTree (GTR), midpoint root
fa <- file.path(OUT, "ASVs_filtered.fa"); aln <- file.path(OUT, "ASVs_aligned.fa")
writeXStringSet(seqs, fa)
system2("mafft", c("--auto", "--thread", THREADS, "--quiet", fa), stdout = aln)
system2("FastTree", c("-nt", "-gtr", "-quiet", aln), stdout = file.path(OUT, "tree_unrooted.nwk"))
tree <- midpoint(read.tree(file.path(OUT, "tree_unrooted.nwk")))
write.tree(tree, file.path(OUT, "tree.nwk"))

# 3. phyloseq object
ps <- phyloseq(otu_table(seqtab, taxa_are_rows = FALSE), tax_table(taxa),
               sample_data(meta), phy_tree(tree), refseq(seqs))
saveRDS(ps, file.path(OUT, "ps.rds"))
