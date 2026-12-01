#!/bin/bash
# Double-click: exposure-side feasibility check (no MS associations are queried).
cd "$(dirname "$0")/.." || exit 1
mkdir -p logs
R=$(command -v Rscript || echo /Library/Frameworks/R.framework/Resources/bin/Rscript)
"$R" scripts/feasibility_check.R 2>&1 | tee "logs/feasibility_$(date +%Y%m%d_%H%M%S).log"
echo; read -n 1 -s -r -p "Finished. Press any key to close this window..."
