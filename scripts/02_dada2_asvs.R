#!/usr/bin/env Rscript
# =============================================================================
# Step:     02_dada2_asvs.R
# Purpose:  Infer ASVs with DADA2 (error models learned per sequencing run), remove chimeras and assign
#           taxonomy with SILVA 138.2.
# Input:    results/01_trim_primers/<sample_id>_{1,2}.fastq.gz; metadata/samples.tsv;
#           data/ref/ SILVA 138.2 files for DADA2 (Zenodo record 14169026)
# Output:   results/02_dada2_asvs/ (seqtab_nochim.rds, taxa.rds, ASVs.fa, ASVs_counts.tsv, ASVs_taxonomy.tsv,
#           read_tracking.tsv)
# Usage:    Rscript scripts/02_dada2_asvs.R [threads]
# =============================================================================
suppressPackageStartupMessages(library(dada2))
setwd(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), ".."))

args <- commandArgs(trailingOnly = TRUE)
THREADS <- if (length(args) >= 1) as.integer(args[1]) else 16
OUT <- "results/02_dada2_asvs"
dir.create(file.path(OUT, "filtered"), recursive = TRUE, showWarnings = FALSE)
set.seed(20261028)

TRUNC_LEN <- c(265, 200)
MAX_EE <- c(2, 2)
MIN_BOOT <- 50
SILVA <- c(genus = "data/ref/silva_nr99_v138.2_toGenus_trainset.fa.gz",
           species = "data/ref/silva_v138.2_assignSpecies.fa.gz")

meta <- read.delim("metadata/samples.tsv")
input <- function(id, r) file.path("results/01_trim_primers", sprintf("%s_%d.fastq.gz", id, r))
output <- function(id, r) file.path(OUT, "filtered", sprintf("%s_%d.fastq.gz", id, r))

# 1. Quality filtering and truncation
filt <- filterAndTrim(input(meta$sample_id, 1), output(meta$sample_id, 1),
                      input(meta$sample_id, 2), output(meta$sample_id, 2),
                      truncLen = TRUNC_LEN, maxN = 0, maxEE = MAX_EE, truncQ = 2,
                      rm.phix = TRUE, compress = TRUE, multithread = THREADS)
rownames(filt) <- meta$sample_id

# 2. Error models, denoising and merging of pairs, per sequencing run
tables <- list(); tracking <- list()
for (run in unique(meta$sequencing_run)) {
  ids <- meta$sample_id[meta$sequencing_run == run]
  ids <- ids[filt[ids, "reads.out"] > 0]
  fF <- setNames(output(ids, 1), ids); fR <- setNames(output(ids, 2), ids)
  errF <- learnErrors(fF, nbases = 1e8, randomize = TRUE, multithread = THREADS)
  errR <- learnErrors(fR, nbases = 1e8, randomize = TRUE, multithread = THREADS)
  dF <- dada(fF, err = errF, pool = "pseudo", multithread = THREADS)
  dR <- dada(fR, err = errR, pool = "pseudo", multithread = THREADS)
  mer <- mergePairs(dF, fF, dR, fR, minOverlap = 12)
  tables[[run]] <- makeSequenceTable(mer)
  n <- function(x) sapply(x, function(y) sum(getUniques(y)))
  tracking[[run]] <- data.frame(sample_id = ids, denoisedF = n(dF), denoisedR = n(dR), merged = n(mer))
}

# 3. Merge runs and remove chimeras
seqtab <- if (length(tables) > 1) mergeSequenceTables(tables = tables) else tables[[1]]
nochim <- removeBimeraDenovo(seqtab, method = "consensus", multithread = THREADS)

# 4. Taxonomy
taxa <- assignTaxonomy(nochim, SILVA[["genus"]], minBoot = MIN_BOOT, multithread = THREADS)
taxa <- addSpecies(taxa, SILVA[["species"]])

# 5. Outputs
trk <- merge(data.frame(sample_id = rownames(filt), input = filt[, 1], filtered = filt[, 2]),
             do.call(rbind, tracking), all.x = TRUE)
trk$nonchim <- rowSums(nochim)[trk$sample_id]
trk$pct_final <- round(100 * trk$nonchim / trk$input, 1)
write.table(trk, file.path(OUT, "read_tracking.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

asv <- sprintf("ASV_%04d", seq_len(ncol(nochim)))
writeLines(paste0(">", asv, "\n", colnames(nochim)), file.path(OUT, "ASVs.fa"))
counts <- t(nochim); rownames(counts) <- asv
write.table(counts, file.path(OUT, "ASVs_counts.tsv"), sep = "\t", quote = FALSE, col.names = NA)
tx <- taxa; rownames(tx) <- asv
write.table(tx, file.path(OUT, "ASVs_taxonomy.tsv"), sep = "\t", quote = FALSE, col.names = NA)
saveRDS(nochim, file.path(OUT, "seqtab_nochim.rds")); saveRDS(taxa, file.path(OUT, "taxa.rds"))
