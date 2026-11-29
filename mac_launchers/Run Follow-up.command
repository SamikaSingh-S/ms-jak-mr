#!/bin/bash
# Double-click: runs followup_analyses.R (H1 replication, H2 known-drug panel, H3 TYK2 protein).
cd "$(dirname "$0")/.." || exit 1
mkdir -p logs
R=$(command -v Rscript || echo /Library/Frameworks/R.framework/Resources/bin/Rscript)
"$R" scripts/followup_analyses.R 2>&1 | tee "logs/followup_$(date +%Y%m%d_%H%M%S).log"
echo; read -n 1 -s -r -p "Finished. Press any key to close this window..."
