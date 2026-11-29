# JAK1/JAK2/JAK3 expression and multiple sclerosis — Mendelian randomization study

Authors: Samika Singh (Timberline High School, Boise) and Santosh Kumar (Department of Computer Engineering, National Institute of Technology Kurukshetra)
Manuscript (v2, 28 Nov 2026): Google Doc "JAK1 expression and MS risk – MR paper v2"
Code repository: https://github.com/SamikaSingh-S/ms-jak-mr

## How to run (double-click in Finder)
Always run from this folder; every script reads `data/` and writes `results/`, `logs/` and `figures/` here.

| Launcher | What it does |
|---|---|
| `Run MR Study.command` | Full pipeline: notebook (GTEx, eQTLGen, MR, coloc, PheWAS) + all MetaBrain scripts + checks (`run_all_mac.sh`) |
| `Continue MR Study.command` | Same, but skips the notebook (steps 3–9 only) |
| `Extract MetaBrain Regions.command` | Cuts JAK/TYK2 regions out of the big MetaBrain chromosome files |
| `Download Extra Data.command` | Downloads MetaBrain chr10/chr12 and Bryois cell-type eQTLs |
| `Get FinnGen MS.command` | Downloads FinnGen R13 MS summary stats, then runs the follow-up analyses |
| `Run Follow-up.command` | Replication (FinnGen + UK Biobank), known-drug panel, TYK2 pQTL check |
| `Run Panel Coloc.command` | Colocalization for the known-drug panel |
| `Run Cell Type.command` | JAK1 in eight brain cell types (Bryois 2022) |
| `Feasibility Check.command` | Exposure-side checks only (no MS outcome data) |
| `Make Figures.command` | Rebuilds Figures 1–3 from `results/` |

The OpenGWAS token must be in `~/.Renviron` as `OPENGWAS_JWT=...` (it expires every 14 days). Never put it in this folder.

## Folder layout
```
Final copy/
├── README.md                  this file
├── *.command                  double-click launchers (above)
├── run_all_mac.sh             main pipeline runner
├── MR_Study_Complete.ipynb    analysis notebook (source)
├── MR_Study_Run.ipynb         executed notebook with outputs
├── scripts/                   all R / Python / shell analysis code
├── data/                      downloaded inputs (MetaBrain, Bryois, FinnGen, eQTL/GWAS extracts) – large, not for GitHub
├── results/                   every number in the paper comes from a file here
├── figures/                   Figure 1–3 (PNG + PDF)
├── logs/                      run logs (latest runs)
├── docs/                      analysis plan (written before the follow-up analyses)
└── archive/                   old versions, backups, superseded logs, temp files (not needed to run anything)
```

## Scripts → paper
| Script | Paper section |
|---|---|
| `MR_Study_Complete.ipynb` | GTEx/eQTLGen MR, GTEx colocalization, PheWAS (Supp. S1, Note S4) |
| `scripts/metabrain_jak1.R`, `jak1_ingene_meta.R` | Primary MetaBrain JAK1 estimate and sensitivity (Table 2, Supp. S2) |
| `scripts/metabrain_isoforms.R` | JAK2, JAK3, TYK2 in MetaBrain |
| `scripts/metabrain_coloc.R` | Full-region colocalization (Table 3, Figure 2) |
| `scripts/metabrain_scale.py`, `brain_vs_blood_calibrated.py` | Brain–blood scale calibration (Section 3.6, Supp. S3) |
| `scripts/tyk2_p1104a_lookup.py` | TYK2 P1104A direction check (Figure 3) |
| `scripts/followup_analyses.R` | FinnGen + UK Biobank replication; known-drug panel (Table 2, Supp. S5–S7) |
| `scripts/panel_coloc.R` | Known-drug panel colocalization (Supp. S5) |
| `scripts/jak1_celltype.R` | Brain cell types (Table 4) |
| `scripts/instrument_validity.R`, `phewas_metabrain.R` | Pleiotropy checks (Supp. Note S4) |
| `scripts/verify_results.R` | Re-checks key numbers after a run |
| `scripts/make_figures.py` | Figures 1–3 |

## Data access notes
MetaBrain files may not be redistributed (cite de Klein et al. 2023). FinnGen: cite Kurki et al. 2023 and acknowledge FinnGen. Bryois et al. 2022: Zenodo 6104982 (CC BY 4.0).
