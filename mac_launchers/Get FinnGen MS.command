#!/bin/bash
# Double-click: downloads FinnGen R13 (DF13) MS summary statistics (public Google Cloud bucket, per the FinnGen
# registration email of 29 Nov 2026), then re-runs the follow-up analyses (H1 now uses DF13 instead of R5).
cd "$(dirname "$0")/.." || exit 1
mkdir -p logs data
LOG="logs/finngen_$(date +%Y%m%d_%H%M%S).log"
B=https://storage.googleapis.com/finngen-public-data-r13/summary_stats
curl -fsSL --retry 3 -o data/finngen_R13_manifest.tsv "$B/finngen_R13_manifest.tsv" 2>>"$LOG" || echo "manifest download failed" | tee -a "$LOG"
URL=$(awk -F'\t' '$1=="G6_MS"' data/finngen_R13_manifest.tsv 2>/dev/null | grep -oE 'https://storage.googleapis.com/[^[:space:]]*G6_MS\.gz' | head -1)
[ -z "$URL" ] && URL="$B/release/finngen_R13_G6_MS.gz"
echo "manifest row:" | tee -a "$LOG"; awk -F'\t' 'NR==1 || $1=="G6_MS"' data/finngen_R13_manifest.tsv 2>/dev/null | tee -a "$LOG"
echo "downloading $URL" | tee -a "$LOG"
curl -fL --retry 3 -C - -o data/finngen_R13_G6_MS.gz "$URL" 2>>"$LOG"
if gzip -t data/finngen_R13_G6_MS.gz 2>/dev/null; then
  ls -l data/finngen_R13_G6_MS.gz | tee -a "$LOG"; gzip -dc data/finngen_R13_G6_MS.gz | head -1 | tee -a "$LOG"
  echo "download OK - running follow-up analyses" | tee -a "$LOG"
  R=$(command -v Rscript || echo /Library/Frameworks/R.framework/Resources/bin/Rscript)
  "$R" scripts/followup_analyses.R 2>&1 | tee "logs/followup_$(date +%Y%m%d_%H%M%S).log"
else
  echo "FAILED: data/finngen_R13_G6_MS.gz missing or incomplete" | tee -a "$LOG"
fi
echo; read -n 1 -s -r -p "Finished. Press any key to close this window..."
