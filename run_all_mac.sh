#!/bin/bash
# Rebuild data/ and results/ for the JAK-MS Mendelian randomization study on a Mac.
#
# Run it by double-clicking "Run MR Study.command" in the same folder, or in Terminal:
#   bash ~/Documents/Research/MR_research/Final\ copy/run_all_mac.sh
#
# What it does, stopping at the first failure:
#   0. checks R, Jupyter and the R packages are installed (installs what it can)
#   1. moves the old data/ aside and creates fresh data/, results/ and logs/
#   2. runs MR_Study_Complete.ipynb top to bottom in ONE R kernel session
#   3-7. runs the five follow-up R scripts
#   8. downloads the GWAS Catalog record and runs tyk2_p1104a_lookup.py
#   8b-8d. MetaBrain scale check, full-region MetaBrain colocalisation, calibrated brain-vs-blood
#   9. checks the key numbers with verify_results.R
#
# Safety rules it follows: it never prints or copies your OpenGWAS token, and it
# never turns off certificate checking. A 401 or a certificate error stops it.

set -u
# The project is whatever folder this script sits in (Final copy).
PROJ="$(cd "$(dirname "$0")" && pwd)"
cd "$PROJ" || { echo "Can't open $PROJ"; exit 1; }
STAMP=$(date +%Y%m%d_%H%M%S)

say()  { printf '\n\033[1m== %s\033[0m\n' "$*"; }
die()  { printf '\n\033[31mSTOPPED: %s\033[0m\n' "$*"; exit 1; }

# Explain a failed step by looking at its log. Never prints the token.
diagnose() {
  local log="$1"
  if grep -qiE 'code: ?401|HTTP 401|401 Unauthori[sz]ed|status.{0,10}401' "$log"; then
    die "OpenGWAS answered HTTP 401 - your token has expired (they last 14 days).
Get a new one at https://api.opengwas.io/profile/ , replace the OPENGWAS_JWT line
in ~/.Renviron, then run this script again."
  fi
  if grep -qiE 'certificate|SSL|CERTIFICATE_VERIFY_FAILED' "$log"; then
    echo; tail -n 25 "$log"
    die "Certificate (TLS) error - see the lines above. Verification was NOT turned off.
Send this message back to Claude."
  fi
  echo; tail -n 40 "$log"
  die "step failed - full log: $log"
}

# ---------------------------------------------------------------- 0. tools
say "0. Checking R, Jupyter and packages"

RSCRIPT=""
for c in "$(command -v Rscript 2>/dev/null)" \
         /Library/Frameworks/R.framework/Resources/bin/Rscript \
         /opt/homebrew/bin/Rscript /usr/local/bin/Rscript; do
  [ -n "$c" ] && [ -x "$c" ] && { RSCRIPT="$c"; break; }
done
if [ -z "$RSCRIPT" ]; then
  if command -v brew >/dev/null 2>&1; then
    echo "R is not installed - installing it with Homebrew (it may ask for your Mac password)."
    brew install --cask r || die "Homebrew could not install R."
    RSCRIPT=/Library/Frameworks/R.framework/Resources/bin/Rscript
  else
    open "https://cloud.r-project.org/bin/macosx/" 2>/dev/null
    die "R is not installed. A CRAN page has opened: download the Apple silicon
(arm64) R .pkg, double-click it to install, then run this script again."
  fi
fi
echo "R: $("$RSCRIPT" --version 2>&1 | head -n 1)"

# The token must exist and be filled in, but is never shown. R reads ./.Renviron
# (this project folder) if it exists, and only otherwise ~/.Renviron.
if [ -f "$PROJ/.Renviron" ]; then RENV="$PROJ/.Renviron"; else RENV="$HOME/.Renviron"; fi
grep -qE '^[[:space:]]*OPENGWAS_JWT[[:space:]]*=[[:space:]]*[^[:space:]#]' "$RENV" 2>/dev/null \
  || die "No OpenGWAS token in $RENV. Open it (open -e \"$RENV\"), paste your token
straight after OPENGWAS_JWT= , save, and run this again."
echo "OpenGWAS token: present in $RENV (not displayed)"

PY="$(command -v python3 || true)"
[ -n "$PY" ] || die "python3 not found. Install it from https://www.python.org/downloads/macos/"
if ! command -v jupyter >/dev/null 2>&1 || ! jupyter nbconvert --version >/dev/null 2>&1; then
  echo "Installing Jupyter for your user..."
  "$PY" -m pip install --user --quiet notebook nbconvert \
    || die "Could not install Jupyter with pip. Install it (e.g. 'pip3 install notebook') and re-run."
  export PATH="$("$PY" -m site --user-base)/bin:$PATH"
fi
"$PY" -m pip install --user --quiet certifi >/dev/null 2>&1 || true
echo "Jupyter: $(jupyter nbconvert --version 2>/dev/null)"

mkdir -p logs
cat > logs/setup_packages.R <<'RS'
options(repos = c(CRAN = "https://cloud.r-project.org"))
cran <- c("gtexr", "ieugwasr", "dplyr", "purrr", "readr", "tidyr", "httr",
          "jsonlite", "coloc", "MASS", "IRkernel")
need <- cran[!vapply(cran, requireNamespace, logical(1), quietly = TRUE)]
if (length(need)) { cat("installing:", need, "\n"); install.packages(need) }
if (!requireNamespace("TwoSampleMR", quietly = TRUE))
  install.packages("TwoSampleMR",
                   repos = c("https://mrcieu.r-universe.dev", "https://cloud.r-project.org"))
missing <- c(cran, "TwoSampleMR")[!vapply(c(cran, "TwoSampleMR"), requireNamespace,
                                          logical(1), quietly = TRUE)]
if (length(missing)) stop("still missing: ", paste(missing, collapse = ", "))
IRkernel::installspec(user = TRUE)
cat("all R packages ready\n")
RS
"$RSCRIPT" logs/setup_packages.R > logs/00_setup.log 2>&1 || diagnose logs/00_setup.log
tail -n 1 logs/00_setup.log
jupyter kernelspec list 2>/dev/null | grep -qE '^[[:space:]]*ir[[:space:]]' \
  || die "The R kernel (ir) did not register with Jupyter - see logs/00_setup.log"

# "--skip-notebook" (used by "Continue MR Study.command") keeps data/ and results/
# as they are and goes straight to the checks after the notebook, then steps 3-9.
SKIP_NB=0; [ "${1:-}" = "--skip-notebook" ] && SKIP_NB=1
if [ "$SKIP_NB" = 1 ]; then
  say "1-2. Skipping the notebook (already run) - using existing data/ and results/"
  [ -f MR_Study_Run.ipynb ] || die "MR_Study_Run.ipynb not found - run the full 'Run MR Study.command' first."
else
# ---------------------------------------------------------------- 1. folders
say "1. Creating fresh data/ and results/"
# keep data/metabrain/ (the large MetaBrain downloads) in place; set everything else aside
if [ -d data ] && [ -n "$(ls -A data 2>/dev/null | grep -v '^metabrain$')" ]; then
  mkdir -p "data_previous_$STAMP"
  for x in data/* data/.[!.]*; do
    [ -e "$x" ] || continue
    [ "$(basename "$x")" = "metabrain" ] && continue
    mv "$x" "data_previous_$STAMP/"
  done
  echo "old data/ files kept in data_previous_$STAMP/ (data/metabrain/ left in place)"
fi
if [ -d results ] && [ -n "$(ls -A results 2>/dev/null)" ]; then
  mv results "results_previous_$STAMP" && echo "old results/ kept as results_previous_$STAMP/"
fi
mkdir -p data results

# ---------------------------------------------------------------- 2. notebook
say "2. Running MR_Study_Complete.ipynb in one R kernel (this takes a while)"
# OpenGWAS sometimes answers "502/503/504 Bad Gateway" when it is busy. That is a
# server-side hiccup, so wait and re-run the whole notebook (top to bottom, one
# kernel) up to 3 times in total before giving up.
attempt=1
while :; do
  if jupyter nbconvert --to notebook --execute \
       --ExecutePreprocessor.kernel_name=ir --ExecutePreprocessor.timeout=-1 \
       --output MR_Study_Run.ipynb MR_Study_Complete.ipynb > logs/02_notebook.log 2>&1; then
    break
  fi
  if [ "$attempt" -lt 3 ] && grep -qE 'Server code: 50[234]|Server error: 50[234]|50[234] Bad Gateway|Service Unavailable|Gateway Time-?out' logs/02_notebook.log; then
    cp logs/02_notebook.log "logs/02_notebook_attempt${attempt}_server_error.log"
    echo "OpenGWAS server was busy (HTTP 5xx) on attempt $attempt - waiting 5 minutes, then re-running the notebook from the top..."
    sleep 300
    attempt=$((attempt + 1))
    continue
  fi
  diagnose logs/02_notebook.log
done
fi  # end of SKIP_NB block
if grep -qE 'skipped \(empty/missing\): [A-Za-z0-9_]' MR_Study_Run.ipynb; then
  grep -o 'skipped (empty/missing): [A-Za-z0-9_]*' MR_Study_Run.ipynb | sort -u
  die "cell 117 skipped tables (listed above), so results/ is incomplete."
fi
# the 18 tables cell 117 exports
missing18=""
for t in mr_jak1_brain_wald mr_jak3_brain_wald mr_blood_jak1 mr_blood_jak2 mr_blood_jak3 \
         mr_tyk2_brain mr_tyk2_blood meta_jak1_brain_ld_aware per_tissue_z \
         comorbidity_jak1 comorbidity_jak3 phewas_raw phewas_neale_confirmatory \
         coloc_maf_vs_sdy coloc_blood_sdY coloc_blood_MAF coloc_jak1_brain coloc_jak3_brain; do
  [ -f "results/$t.csv" ] || missing18="$missing18 $t"
done
echo "notebook finished; results/ has $(ls results | wc -l | tr -d ' ') files in total"
[ -z "$missing18" ] && echo "all 18 cell-117 tables present" \
  || die "cell-117 tables missing from results/:$missing18"

# ---------------------------------------------------------------- 3-7. scripts
step=3
for s in metabrain_jak1.R metabrain_isoforms.R instrument_validity.R \
         jak1_ingene_meta.R phewas_metabrain.R; do
  say "$step. Rscript $s"
  log="logs/0${step}_${s%.R}.log"
  "$RSCRIPT" "scripts/$s" > "$log" 2>&1 || diagnose "$log"
  tail -n 2 "$log"
  step=$((step + 1))
done

# ---------------------------------------------------------------- 8. TYK2
say "8. tyk2_p1104a_lookup.py"
# GWAS Catalog API v1 was retired (HTTP 410); the script now fetches from v2 itself.
"$PY" scripts/tyk2_p1104a_lookup.py > logs/08_tyk2.log 2>&1 || diagnose logs/08_tyk2.log
tail -n 25 logs/08_tyk2.log

# ---------------------------------------------------------------- 8b-8d. MetaBrain extensions
say "8b. metabrain_scale.py (MetaBrain / GTEx / eQTLGen effect-size scales)"
"$PY" scripts/metabrain_scale.py > logs/08b_metabrain_scale.log 2>&1 || diagnose logs/08b_metabrain_scale.log
cat logs/08b_metabrain_scale.log

say "8c. Rscript metabrain_coloc.R (full-region MetaBrain colocalisation)"
"$RSCRIPT" scripts/metabrain_coloc.R > logs/08c_metabrain_coloc.log 2>&1 || diagnose logs/08c_metabrain_coloc.log
tail -n 14 logs/08c_metabrain_coloc.log

say "8d. brain_vs_blood_calibrated.py (brain vs blood on a common scale)"
"$PY" scripts/brain_vs_blood_calibrated.py > logs/08d_brain_vs_blood.log 2>&1 || diagnose logs/08d_brain_vs_blood.log
cat logs/08d_brain_vs_blood.log

# ---------------------------------------------------------------- 9. verify
say "9. Checking the numbers"
"$RSCRIPT" scripts/verify_results.R 2>&1 | tee logs/09_verify.log

say "Done. data/, results/ and logs/ are in $PROJ"
