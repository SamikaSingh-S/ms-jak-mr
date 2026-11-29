#!/bin/bash
# Double-click: extracts any new MetaBrain regions (if the chromosome files are present) and runs panel_coloc.R.
cd "$(dirname "$0")/.." || exit 1
mkdir -p logs data/metabrain/regions
KEEP='{print $1"\t"$2"\t"$3"\t"$4"\t"$5"\t"$6"\t"$7"\t"$8"\t"$9"\t"$10"\t"$11"\t"$12"\t"$13"\t"$14"\t"$15"\t"$16"\t"$17}'
for pair in "12 TNFRSF1A" "10 IL2RA"; do
  set -- $pair; gz="data/metabrain/2021-07-23-cortex-EUR-80PCs-chr$1.txt.gz"; out="data/metabrain/regions/$(echo $2 | tr A-Z a-z)_cortex-EUR.tsv"
  if [ -f "$gz" ] && [ ! -s "$out" ]; then echo "extracting $2 from chr$1 ..."; gzip -dc "$gz" | awk -F'\t' -v g="$2" "NR==1 || \$5==g $KEEP" > "$out"; fi
done
R=$(command -v Rscript || echo /Library/Frameworks/R.framework/Resources/bin/Rscript)
"$R" scripts/panel_coloc.R 2>&1 | tee "logs/panel_coloc_$(date +%Y%m%d_%H%M%S).log"
echo; read -n 1 -s -r -p "Finished. Press any key to close this window..."
