#!/bin/bash
# Double-click: JAK1 brain cell-type eQTL analysis (H4, exploratory) -> results/jak1_celltype*.csv
cd "$(dirname "$0")/.." || exit 1
mkdir -p logs
R=$(command -v Rscript || echo /Library/Frameworks/R.framework/Resources/bin/Rscript)
"$R" scripts/jak1_celltype.R 2>&1 | tee "logs/jak1_celltype_$(date +%Y%m%d_%H%M%S).log"
echo; read -n 1 -s -r -p "Finished. Press any key to close this window..."
