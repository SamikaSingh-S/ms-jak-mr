#!/bin/bash
# Double-click this file in Finder to rebuild data/ and results/.
# Everything shown in this window is also saved to logs/ in this folder so Claude can read it.
cd "$(dirname "$0")/.." || { echo "Can't open this folder"; read -n 1 -s; exit 1; }
mkdir -p logs
bash ./run_all_mac.sh 2>&1 | tee "logs/run_all_$(date +%Y%m%d_%H%M%S).log"
echo
read -n 1 -s -r -p "Finished. Press any key to close this window..."
