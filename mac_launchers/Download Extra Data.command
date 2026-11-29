#!/bin/bash
# Double-click: downloads the extra public data for the follow-up analyses (approved by the author 28 Nov 2026).
#  - MetaBrain Cortex-EUR chr10 and chr12 (download.metabrain.nl, 2021-07-23 release; not for redistribution)
#  - Bryois et al. 2022 brain cell-type eQTLs, chr1 for 8 cell types + snp_pos.txt.gz (Zenodo 6104982, CC BY 4.0)
cd "$(dirname "$0")/.." || exit 1
mkdir -p logs data/metabrain data/bryois
LOG="logs/download_$(date +%Y%m%d_%H%M%S).log"
get () { echo "downloading $2 ..." | tee -a "$LOG"; curl -fL --retry 3 -C - -o "$2" "$1" 2>>"$LOG" && ls -l "$2" | tee -a "$LOG" || echo "FAILED: $1" | tee -a "$LOG"; }
MB=https://download.metabrain.nl/2021-07-23-release
for c in 10 12; do get "$MB/2021-07-23-cortex-EUR-80PCs-chr$c.txt.gz" "data/metabrain/2021-07-23-cortex-EUR-80PCs-chr$c.txt.gz"; done
Z=https://zenodo.org/records/6104982/files
for ct in Astrocytes Endothelial.cells Excitatory.neurons Inhibitory.neurons Microglia Oligodendrocytes OPCs...COPs Pericytes; do
  get "$Z/$ct.1.gz?download=1" "data/bryois/$ct.1.gz"; done
get "$Z/snp_pos.txt.gz?download=1" "data/bryois/snp_pos.txt.gz"
echo "ALL DONE" | tee -a "$LOG"
echo; read -n 1 -s -r -p "Finished. Press any key to close this window..."
