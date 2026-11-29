#!/bin/bash
# Double-click: rebuilds the three manuscript figures from results/ and data/ into figures/.
cd "$(dirname "$0")/.." || exit 1
mkdir -p logs
PY=$(command -v python3)
"$PY" scripts/make_figures.py 2>&1 | tee "logs/figures_$(date +%Y%m%d_%H%M%S).log"
echo; read -n 1 -s -r -p "Finished. Press any key to close this window..."
