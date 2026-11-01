# Cecal and farm-environment bacteria in laying hens (16S rRNA V3–V4)

This repository contains the analysis code for:

> Mantilla M, Torres R, Ortiz C, Marchant S. Age-related changes in cecal bacterial communities from rearing to peak lay and their association with farm environmental bacteria, *Salmonella* and *Escherichia coli* in laying hens. *PLOS ONE* (in revision).

It contains the commands and parameters used to process the sequences and to compute every statistic and number reported in the article. It does not include software installation, data download, or the code that draws figures and formats tables.

## Data

- **Raw 16S rRNA reads (V3–V4, Illumina MiSeq 2 × 301 bp, 53 samples):**
  - NCBI SRA, BioProject [PRJNA1260945](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1260945).
  - `metadata/samples.tsv` gives the BioSample and SRA run of each sample, with its source, sample type, week and farm.
  - The scripts expect the reads as `data/raw/<sample_id>_1.fastq.gz` and `data/raw/<sample_id>_2.fastq.gz`.
- **SILVA 138.2 training files for DADA2:**
  - Zenodo record [14169026](https://zenodo.org/records/14169026): `silva_nr99_v138.2_toGenus_trainset.fa.gz` and `silva_v138.2_assignSpecies.fa.gz`.
  - Expected location: `data/ref/`.
- **Sanger chromatograms of the nine isolates:**
  - `data/sanger/` holds the forward 27F and reverse 1492R reads.
  - `metadata/isolates.tsv` describes each isolate.
- **Type-strain 16S rRNA sequences:**
  - `data/isolate_references.fasta`, downloaded from NCBI RefSeq.
  - `metadata/isolate_references.tsv` gives each accession and its role in the tree.

## Steps

Run in order from the repository root. Each step reads the output of the previous ones from `results/`.

| Step | Script | Program | What it does |
|---|---|---|---|
| 01 | `01_trim_primers.sh` | cutadapt | Removes primers 341F/805R and discards pairs without them. |
| 02 | `02_dada2_asvs.R` | DADA2 | Filters reads, learns error models per sequencing run, denoises (pseudo-pooling), merges pairs, removes chimeras, and assigns SILVA 138.2 taxonomy. |
| 03 | `03_filter_tree.R` | phyloseq, MAFFT, FastTree | Filters ASVs (non-prokaryotic, chloroplast, mitochondria, length outside 380–460 bp) and builds the ASV tree. |
| 04 | `04_alpha_diversity.R` | vegan, picante, emmeans | Computes observed ASVs, Shannon and Faith's PD over 100 rarefactions. Cecal samples: `lm(metric ~ week + farm)` with Tukey contrasts. |
| 05 | `05_beta_diversity.R` | phyloseq, vegan | Computes UniFrac and Bray–Curtis over 100 rarefactions; runs PERMANOVA (`adonis2`, 9,999 permutations), betadisper and pairwise PERMANOVA. |
| 06 | `06_differential_abundance.R` | MaAsLin 3, ANCOM-BC2, ALDEx2 | Tests differential abundance of cecal genera by week, adjusted for farm. A genus is age-associated when q < 0.05 in at least two methods. |
| 07 | `07_shared_asvs.R` | phyloseq, vegan | Finds ASVs shared among cecum, cloacal swabs and environmental compartments: proportions of ASVs and reads, and where each shared ASV is more abundant. |
| 08 | `08_text_numbers.R` | phyloseq | Computes read counts, ASVs, retention and phylum percentages reported in the text. |
| 09 | `09_isolate_phylogeny.R` | seqinr, MAFFT, IQ-TREE | Trims the Sanger reads (Mott, Q20), computes identity to type strains, and builds a maximum-likelihood tree (ModelFinder, 1,000 bootstrap replicates) rooted with Pasteurellaceae. |

```bash
bash scripts/01_trim_primers.sh 16
for s in 02_dada2_asvs 03_filter_tree 04_alpha_diversity 05_beta_diversity 06_differential_abundance \
         07_shared_asvs 08_text_numbers 09_isolate_phylogeny; do
    Rscript scripts/$s.R 16
done
```

Random steps use fixed seeds, so the same versions give the same results:
- rarefaction, with seed 20261028 + iteration;
- DADA2 error-model subsampling and ALDEx2, with seed 20261028;
- IQ-TREE, with seed 20261031.

## Software versions

| Program | Version |
|---|---|
| R | 4.5.3 |
| cutadapt | 5.2 |
| DADA2 | 1.38.0 |
| phyloseq | 1.54.2 |
| Biostrings | 2.78.0 |
| MAFFT | 7.526 |
| FastTree | 2.2.0 |
| phangorn | 2.12.1 |
| vegan | 2.7-5 |
| picante | 1.8.2 |
| emmeans | 2.0.4 |
| multcomp | 1.4-32 |
| MaAsLin 3 | 1.2.0 |
| ANCOMBC (ANCOM-BC2) | 2.14.0 |
| ALDEx2 | 1.42.0 |
| seqinr | 4.2-44 |
| IQ-TREE | 3.1.4 |

## License

- Code: MIT ([LICENSE](LICENSE)).
- Sanger chromatograms and metadata: CC BY 4.0.

Please cite the article when you use them.
