#!/bin/bash
# Double-click to continue after the notebook has already finished: runs the five
# follow-up R scripts, the TYK2 lookup and the final number check (steps 3-9).
# Everything shown here is also saved to logs/ so Claude can read it.
cd "$(dirname "$0")/.." || { echo "Can't open this folder"; read -n 1 -s; exit 1; }
mkdir -p logs
bash ./run_all_mac.sh --skip-notebook 2>&1 | tee "logs/continue_$(date +%Y%m%d_%H%M%S).log"
echo
read -n 1 -s -r -p "Finished. Press any key to close this window..."
