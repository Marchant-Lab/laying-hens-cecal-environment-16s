#!/usr/bin/env bash
# =============================================================================
# Step:     01_trim_primers.sh
# Purpose:  Remove the 341F/805R primers with cutadapt and discard read pairs without primers.
# Input:    data/raw/<sample_id>_{1,2}.fastq.gz (SRA runs listed in metadata/samples.tsv)
# Output:   results/01_trim_primers/<sample_id>_{1,2}.fastq.gz, <sample_id>.json, summary.tsv
# Usage:    bash scripts/01_trim_primers.sh [threads]
# =============================================================================
set -euo pipefail
cd "$(dirname "$0")/.."

THREADS=${1:-16}
OUT=results/01_trim_primers
mkdir -p "$OUT"

FWD=CCTACGGGNGGCWGCAG       # 341F
REV=GACTACHVGGGTATCTAATCC   # 805R

for id in $(tail -n +2 metadata/samples.tsv | cut -f1); do
    cutadapt -g "$FWD" -G "$REV" -e 0.1 --no-indels --discard-untrimmed \
        -j "$THREADS" --json "$OUT/$id.json" \
        -o "$OUT/${id}_1.fastq.gz" -p "$OUT/${id}_2.fastq.gz" \
        "data/raw/${id}_1.fastq.gz" "data/raw/${id}_2.fastq.gz" > "$OUT/$id.log"
done

# Summary: input pairs, output pairs and % retained
{
    printf 'sample_id\tpairs_in\tpairs_out\tpct_retained\n'
    for j in "$OUT"/*.json; do
        python3 -c 'import json,sys,os
d=json.load(open(sys.argv[1]))["read_counts"]
print(os.path.basename(sys.argv[1])[:-5], d["input"], d["output"], round(100*d["output"]/d["input"],1), sep="\t")' "$j"
    done
} > "$OUT/summary.tsv"
