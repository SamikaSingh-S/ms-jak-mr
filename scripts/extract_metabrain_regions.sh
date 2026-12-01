#!/usr/bin/env bash
# Pull the JAK/TYK2 cis-eQTL rows out of the full MetaBrain per-chromosome files.
#
# The full files carry three very wide per-dataset columns (18-20:
# DatasetCorrelationCoefficients, DatasetZScores, DatasetSampleSizes) that coloc
# does not need, so we keep only columns 1-17. That is what turns a 1.4 Gb
# chromosome into a file small enough to read into R.
#
# Coordinates are GRCh38. Unlike the top-effects API, these files do carry
# SNPEffectAlleleFreq (col 11), so no 1000G EAF lookup is needed downstream.
set -euo pipefail

DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)/data/metabrain"   # scripts/ lives one level below the project root
OUT="$DIR/regions"
mkdir -p "$OUT"

KEEP='{print $1"\t"$2"\t"$3"\t"$4"\t"$5"\t"$6"\t"$7"\t"$8"\t"$9"\t"$10"\t"$11"\t"$12"\t"$13"\t"$14"\t"$15"\t"$16"\t"$17}'

extract () {          # extract <gz file> <gene symbol> <output tag>
  local gz="$1" gene="$2" tag="$3"
  [[ -f "$gz" ]] || { echo "skip $tag - $(basename "$gz") not present"; return; }
  local dest="$OUT/${tag}.tsv"
  gzip -dc "$gz" \
    | awk -F'\t' -v g="$gene" "NR==1 || \$5==g $KEEP" \
    > "$dest"
  echo "$(printf '%-28s' "$tag") $(( $(wc -l < "$dest") - 1 )) SNPs -> ${dest#"$DIR/"}"
}

CTX="$DIR/2021-07-23-cortex-EUR-80PCs"
CBL="$DIR/2021-07-23-cerebellum-EUR-60PCs"

extract "${CTX}-chr1.txt.gz"  JAK1 jak1_cortex-EUR
extract "${CBL}-chr1.txt.gz"  JAK1 jak1_cerebellum-EUR
extract "${CTX}-chr9.txt.gz"  JAK2 jak2_cortex-EUR
extract "${CTX}-chr19.txt.gz" JAK3 jak3_cortex-EUR
extract "${CTX}-chr19.txt.gz" TYK2 tyk2_cortex-EUR
