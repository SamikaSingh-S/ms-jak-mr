# Genetically predicted JAK1 expression and multiple sclerosis risk

**A Mendelian randomization study with independent replication and a drug-direction check**

Samika Singh¹ and Santosh Kumar²
¹ Timberline High School, Boise, Idaho, USA · ² Department of Computer Engineering, National Institute of Technology Kurukshetra, Haryana, India
Contact: Samika Singh (sngh.samika@gmail.com)

*Manuscript in preparation (version 2, November 2026). This repository contains all code, result tables and figures behind it.*

---

## Summary

Janus kinase (JAK) inhibitors are approved for several immune-mediated diseases, but it is unknown whether any JAK isoform is genetically linked to multiple sclerosis (MS), or in which direction. This study uses two-sample Mendelian randomization (MR) with brain (GTEx v8, MetaBrain) and blood (eQTLGen) expression data for **JAK1, JAK2 and JAK3**, and MS genetic data from the International MS Genetics Consortium (47,429 cases).

| Finding | Estimate |
|---|---|
| Genetically higher JAK1 expression is associated with **lower** MS risk (primary, IMSGC 2019) | OR 0.895 per SD (95% CI 0.853–0.939), p = 5.0 × 10⁻⁶ |
| Independent replication (FinnGen R13 + UK Biobank, 4,681 cases) | OR 0.912 (0.857–0.970), p = 0.003 |
| JAK2 and JAK3 | no association |
| Colocalization over the full JAK1 region | inconclusive (PP.H4 = 0.54) |
| Brain vs blood, after putting both on a common scale | indistinguishable (p = 0.69) |
| Brain cell type carrying the JAK1 signal | excitatory neurons |
| TYK2 direction check (known protective loss-of-function variant P1104A) | expression MR points the **opposite** way |

**Conclusion.** JAK1 expression is modestly but reproducibly associated with MS risk. Because the same method gave the wrong direction for TYK2, the results do not show whether *inhibiting* JAK1 would help or harm in MS.

![Figure 1. Every JAK1 → MS estimate in the study](figures/Figure1_JAK1_forest.png)

---

## Repository layout

```
ms-jak-mr/
├── README.md                  this page
├── CITATION.cff               how to cite this repository
├── run_all_mac.sh             main pipeline (notebook + MetaBrain scripts + checks)
├── MR_Study_Complete.ipynb    main analysis notebook (R kernel): GTEx, eQTLGen, MR, colocalization, PheWAS
├── MR_Study_Run.ipynb         the same notebook after a full run, with all outputs
├── scripts/                   R and Python analysis scripts (table below)
├── results/                   every result table; see results/README.md for what each file is
├── figures/                   Figures 1–3 of the manuscript (PNG and PDF)
├── docs/                      analysis plan for the follow-up analyses, written before they were run
├── mac_launchers/             double-click launchers for macOS (each runs one step from the repo root)
└── data/                      not included – see data/README.md for how to obtain each input
```

## Scripts and where their results appear

| Script | What it does | Manuscript |
|---|---|---|
| `MR_Study_Complete.ipynb` | GTEx brain and eQTLGen blood MR for JAK1/2/3, GTEx colocalization, phenome-wide screen | Supp. Table S1, Supp. Note S4 |
| `scripts/metabrain_jak1.R` | JAK1 MR with MetaBrain cortex and cerebellum instruments, sensitivity analyses | Table 2, Supp. Table S2 |
| `scripts/jak1_ingene_meta.R` | **Primary estimate**: the two in-gene JAK1 signals combined | Table 2, Figure 1 |
| `scripts/metabrain_isoforms.R` | JAK2, JAK3 and TYK2 with MetaBrain | Table 2, Figure 3 |
| `scripts/metabrain_coloc.R` | Full-region colocalization (MetaBrain) | Table 3, Figure 2 |
| `scripts/metabrain_scale.py`, `scripts/brain_vs_blood_calibrated.py` | Scale calibration between eQTL resources; brain vs blood test | Section 3.6, Supp. Table S3 |
| `scripts/tyk2_p1104a_lookup.py` | TYK2 P1104A association from the GWAS Catalog | Figure 3 |
| `scripts/followup_analyses.R` | FinnGen R13 + UK Biobank replication; known-drug calibration panel | Table 2, Supp. Tables S5–S7 |
| `scripts/panel_coloc.R` | Colocalization for the known-drug panel | Supp. Table S5 |
| `scripts/jak1_celltype.R` | JAK1 in eight brain cell types (Bryois et al. 2022) | Table 4 |
| `scripts/instrument_validity.R`, `scripts/phewas_metabrain.R` | Pleiotropy and side-trait checks | Supp. Note S4 |
| `scripts/feasibility_check.R` | Instrument availability checks done before the follow-up analyses | – |
| `scripts/verify_results.R` | Re-checks key numbers after a run | – |
| `scripts/make_figures.py` | Draws Figures 1–3 from `results/` | Figures 1–3 |
| `scripts/extract_metabrain_regions.sh` | Cuts the JAK/TYK2 regions out of the MetaBrain chromosome files | – |

## Reproducing the analysis

**Requirements.** R 4.6 with TwoSampleMR 0.7.9, ieugwasr 1.1.0, coloc 5.2.3 and gtexr 0.2.1; Jupyter with an R kernel; Python 3 with pandas and matplotlib. Full package versions are in `results/session_info.txt`.

**Access.** IEU OpenGWAS requires a free personal token (https://api.opengwas.io). Put it in `~/.Renviron` as `OPENGWAS_JWT=...`; it is read at run time and is never stored in this repository. The other inputs are listed in `data/README.md`.

**Run.** All commands are run from the repository root:

```bash
bash run_all_mac.sh                      # notebook + MetaBrain analyses + checks
Rscript scripts/followup_analyses.R      # replication and known-drug panel (needs FinnGen R13 in data/)
Rscript scripts/panel_coloc.R            # known-drug panel colocalization
Rscript scripts/jak1_celltype.R          # brain cell types (needs Bryois files in data/bryois/)
python3 scripts/make_figures.py          # Figures 1–3
```

On a Mac the same steps can be started by double-clicking the files in `mac_launchers/`.

## Data sources

GTEx v8 · eQTLGen · MetaBrain (de Klein et al., *Nat Genet* 2023) · Bryois et al., *Nat Neurosci* 2022 · IMSGC 2019 (*Science* 2019) · FinnGen R13 (Kurki et al., *Nature* 2023) · UK Biobank via the MRC IEU GWAS pipeline · GWAS Catalog. We acknowledge the participants and investigators of all of these studies, including the FinnGen study.

## Reporting and transparency

- Reported according to STROBE-MR (Skrivankova et al., *JAMA* 2021).
- The follow-up analyses (replication, known-drug panel, cell types) followed a written plan (`docs/ANALYSIS_PLAN_2026-11-28.md`) prepared before those data were queried; it was not registered on a public platform. Deviations are listed in `results/followup_deviations.txt`.
- AI assistance: Claude (Anthropic) wrote substantial parts of the analysis code and helped run and check the pipeline. The authors reviewed the code and results and take responsibility for them.

## Citation

See `CITATION.cff`, or cite: Singh S, Kumar S. *Genetically predicted JAK1 expression and multiple sclerosis risk: a Mendelian randomization study with independent replication and a drug-direction check.* Manuscript in preparation, 2026. Code: https://github.com/SamikaSingh-S/ms-jak-mr
