#!/usr/bin/env Rscript
# =============================================================================
# Step:     09_isolate_phylogeny.R
# Purpose:  Identity of the partial 16S rRNA gene sequences (Sanger) of the isolates to type strains, and
#           maximum-likelihood tree (IQ-TREE) of the Salmonella and E. coli isolates rooted with Pasteurellaceae.
# Input:    data/sanger/*.ab1; data/isolate_references.fasta; metadata/isolates.tsv; metadata/isolate_references.tsv
# Output:   results/09_isolate_phylogeny/ (trimmed_reads.tsv, isolates.fasta, alignments, isolate_identity.tsv,
#           iqtree.* including iqtree.treefile, summary.tsv)
# Usage:    Rscript scripts/09_isolate_phylogeny.R [threads]
# =============================================================================
suppressPackageStartupMessages(library(seqinr))
setwd(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), ".."))

args <- commandArgs(trailingOnly = TRUE)
THREADS <- if (length(args) >= 1) as.integer(args[1]) else 4
OUT <- "results/09_isolate_phylogeny"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

Q_MIN <- 20       # Mott trimming: segment with the highest sum of (Q − 20)
BOOT <- 1000      # standard non-parametric bootstrap
SEED <- 20261031

iso <- read.delim("metadata/isolates.tsv")
refs <- read.delim("metadata/isolate_references.tsv")

# 1. Forward reads (27F) trimmed by quality. The reverse reads failed or are short in 5 of 9 isolates,
#    so contigs are not assembled.
mott <- function(q) {
  s <- cumsum(q - Q_MIN); best <- 0; start <- 1; end <- 0; min_s <- 0; min_i <- 0
  for (i in seq_along(s)) {
    if (s[i] - min_s > best) { best <- s[i] - min_s; start <- min_i + 1; end <- i }
    if (s[i] < min_s) { min_s <- s[i]; min_i <- i }
  }
  c(start, end)
}
reads <- do.call(rbind, lapply(seq_len(nrow(iso)), function(i) {
  ab <- suppressWarnings(read.abif(file.path("data/sanger", iso$ab1_forward[i])))$Data
  b <- strsplit(ab[["PBAS.2"]], "")[[1]]; q <- utf8ToInt(ab[["PCON.2"]])  # PCON: one quality byte per base
  r <- mott(q)
  data.frame(isolate = iso$isolate[i], raw_length = length(b), start = r[1], end = r[2], length = r[2] - r[1] + 1,
             mean_q = round(mean(q[r[1]:r[2]]), 1), n_ambiguous = sum(!b[r[1]:r[2]] %in% c("A", "C", "G", "T")),
             seq = paste(b[r[1]:r[2]], collapse = ""))
}))
write.table(reads[names(reads) != "seq"], file.path(OUT, "trimmed_reads.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.fasta(as.list(reads$seq), reads$isolate, file.path(OUT, "isolates.fasta"))

# 2. RefSeq 16S sequences of type strains (NCBI accessions in metadata/isolate_references.tsv)
rs <- read.fasta("data/isolate_references.fasta", as.string = TRUE, forceDNAtolower = FALSE)
names(rs) <- sub("\\..*", "", names(rs))
stopifnot(setequal(names(rs), refs$accession))

# 3. Identity of each isolate to each reference (MAFFT L-INS-i joint alignment, positions without gaps in both)
align <- function(seqs, file) {
  tmp <- tempfile(fileext = ".fasta")
  write.fasta(lapply(seqs, toupper), names(seqs), tmp)
  system2("mafft", c("--localpair", "--maxiterate", "1000", "--thread", THREADS, "--quiet", tmp), stdout = file)
  a <- read.fasta(file, forceDNAtolower = FALSE)
  do.call(rbind, lapply(a, function(x) toupper(as.character(x))))
}
all_seqs <- c(setNames(as.list(reads$seq), reads$isolate), as.list(unlist(rs)))
m <- align(all_seqs, file.path(OUT, "alignment_identity.fasta"))
base <- c("A", "C", "G", "T")
ident <- do.call(rbind, lapply(reads$isolate, function(i) do.call(rbind, lapply(refs$accession, function(r) {
  ok <- m[i, ] %in% base & m[r, ] %in% base
  data.frame(isolate = i, accession = r, positions = sum(ok), differences = sum(m[i, ok] != m[r, ok]),
             identity = round(100 * mean(m[i, ok] == m[r, ok]), 2))
}))))
ident <- merge(ident, refs[c("accession", "species", "strain")])
ident <- ident[order(ident$isolate, -ident$identity), ]
write.table(ident, file.path(OUT, "isolate_identity.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# 4. Tree alignment: isolates in the tree + ingroup/outgroup references, trimmed to the region covered by all isolates
in_tree <- iso$isolate[iso$in_tree == "yes"]
ref_tree <- refs[refs$role %in% c("ingroup", "outgroup"), ]
m <- align(c(all_seqs[in_tree], all_seqs[ref_tree$accession]), file.path(OUT, "alignment_full.fasta"))
covered <- apply(m[in_tree, , drop = FALSE], 2, function(x) x %in% base)
from <- max(apply(covered, 1, function(x) min(which(x)))); to <- min(apply(covered, 1, function(x) max(which(x))))
m <- m[, from:to]; m <- m[, colSums(m != "-") > 0]
f_aln <- file.path(OUT, "alignment_tree.fasta")
write.fasta(lapply(seq_len(nrow(m)), function(i) m[i, ]), rownames(m), f_aln)

# 5. IQ-TREE: model selection (ModelFinder, BIC) + 1,000 standard bootstrap replicates, outgroup Pasteurellaceae.
#    One thread: with such a short alignment more threads make it slower.
system2("iqtree", c("-s", f_aln, "-m", "MFP", "-b", BOOT, "-o", paste(ref_tree$accession[ref_tree$role == "outgroup"], collapse = ","),
                    "-seed", SEED, "-T", 1, "--prefix", file.path(OUT, "iqtree"), "-redo", "--quiet"))
model <- sub(".*: ", "", grep("^Best-fit model according to BIC", readLines(file.path(OUT, "iqtree.iqtree")), value = TRUE))
writeLines(c(sprintf("model_bic\t%s", model), sprintf("sequences\t%d", nrow(m)), sprintf("positions\t%d", ncol(m)),
             sprintf("isolates_in_tree\t%d", length(in_tree))), file.path(OUT, "summary.tsv"))
