#!/bin/bash
# Double-click in Finder. Moves the four MetaBrain downloads from ~/Downloads into
# data/metabrain/ in this folder, then pulls out the JAK1/JAK2/JAK3/TYK2 rows with
# extract_metabrain_regions.sh. Output goes to data/metabrain/regions/.
cd "$(dirname "$0")/.." || { echo "Can't open this folder"; read -n 1 -s; exit 1; }
mkdir -p data/metabrain logs
rm -f data/metabrain/*.part logs/metabrain_copy.sh logs/metabrain_copy.log   # leftovers from an earlier attempt
LOG="logs/extract_metabrain_$(date +%Y%m%d_%H%M%S).log"
{
  missing=0
  for f in 2021-07-23-cortex-EUR-80PCs-chr1.txt.gz 2021-07-23-cerebellum-EUR-60PCs-chr1.txt.gz \
           2021-07-23-cortex-EUR-80PCs-chr9.txt.gz 2021-07-23-cortex-EUR-80PCs-chr19.txt.gz; do
    if [ -f "data/metabrain/$f" ]; then echo "already here: $f"
    elif [ -f "$HOME/Downloads/$f" ]; then mv "$HOME/Downloads/$f" data/metabrain/ && echo "moved from Downloads: $f"
    else echo "MISSING (not in Downloads or data/metabrain): $f"; missing=1; fi
  done
  [ "$missing" = 0 ] || echo "Some files are missing - the extraction will skip them."
  echo
  bash scripts/extract_metabrain_regions.sh && echo && echo "EXTRACTION DONE" || echo "EXTRACTION FAILED - see above"
} 2>&1 | tee "$LOG"
echo
read -n 1 -s -r -p "Finished. Press any key to close this window..."
