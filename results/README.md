# results/

Every number in the manuscript comes from a file in this folder. Files are written by the scripts named below; re-running a script overwrites its files.

## Used in the manuscript

| File | Contents | Written by | Manuscript |
|---|---|---|---|
| `jak1_ingene_meta.csv` | **Primary estimate**: rs2230588 + rs1390956 combined (OR 0.895) | jak1_ingene_meta.R | Table 2, Fig. 1 |
| `followup_h1_replication.csv` | FinnGen R13, UK Biobank and their meta-analysis (and the superseded FinnGen R5 run) | followup_analyses.R | Table 2, Fig. 1, Supp. S7 |
| `metabrain_vs_gtex_jak1.csv` | All MetaBrain and GTEx JAK1 estimates side by side | metabrain_jak1.R | Table 2, Fig. 1 |
| `mr_metabrain_jak1_cortex.csv`, `_cerebellum.csv`, `_ldpruned.csv`, `_tightcis.csv` | MetaBrain JAK1 estimates by instrument set and method | metabrain_jak1.R | Table 2 |
| `mr_metabrain_jak1_heterogeneity.csv`, `_leaveoneout.csv`, `_cortex_singlesnp.csv` | Cochran's Q, leave-one-out, single-SNP estimates | metabrain_jak1.R | Section 3.2, Supp. S2 |
| `metabrain_jak1_cortex_instruments.csv`, `metabrain_jak1_harmonised.csv`, `metabrain_jak1_steiger.csv`, `metabrain_jak1_ld_r2.csv` | MetaBrain JAK1 instruments, harmonised data, Steiger test, LD between instruments | metabrain_jak1.R | Supp. S2 |
| `mr_metabrain_isoforms.csv`, `mr_metabrain_isoforms_full.csv`, `metabrain_isoform_instruments.csv` | JAK2, JAK3, TYK2 with MetaBrain | metabrain_isoforms.R | Table 2, Fig. 3 |
| `mr_jak1_brain_wald.csv`, `mr_jak3_brain_wald.csv` | GTEx brain estimates per tissue | notebook | Supp. S1, Fig. 1B |
| `mr_blood_jak1.csv`, `mr_blood_jak2.csv`, `mr_blood_jak3.csv` | eQTLGen blood estimates | notebook | Table 2 |
| `mr_tyk2_brain.csv`, `mr_tyk2_blood.csv`, `tyk2_p1104a_gwascatalog.csv` | TYK2 expression MR and the P1104A association | notebook, tyk2_p1104a_lookup.py | Fig. 3 |
| `coloc_jak1_brain.csv`, `coloc_jak3_brain.csv`, `coloc_blood_MAF.csv` | GTEx and blood colocalization (significant variants only) | notebook | Table 3 |
| `metabrain_coloc.csv` | Full-region MetaBrain colocalization, including the prior sensitivity | metabrain_coloc.R | Table 3, Fig. 2 |
| `metabrain_scale_calibration.csv`, `brain_vs_blood_calibrated.csv` | Scale calibration and brain-vs-blood tests | metabrain_scale.py, brain_vs_blood_calibrated.py | Section 3.6, Supp. S3 |
| `jak1_celltype.csv`, `jak1_celltype_key_snps.csv` | JAK1 in eight brain cell types | jak1_celltype.R | Table 4 |
| `followup_h2_panel.csv`, `panel_coloc.csv` | Known-drug calibration panel and its colocalization | followup_analyses.R, panel_coloc.R | Supp. S5 |
| `phewas_metabrain_confirmatory.csv`, `phewas_neale_confirmatory.csv`, `comorbidity_jak1.csv`, `comorbidity_jak3.csv` | Side-trait and comorbidity tests | phewas_metabrain.R, notebook | Supp. Note S4 |
| `outcome_datasets.csv` | Outcome datasets used | instrument_validity.R | Table 1 |
| `followup_deviations.txt` | Deviations from the written analysis plan | followup_analyses.R | Supp. S6 |

## Supporting files (checks, raw screens and logs)

| File | Contents |
|---|---|
| `phewas_raw.csv`, `phewas_metabrain_raw.csv` | Raw phenome-wide screen hits before filtering |
| `instrument_validity.txt` | Pleiotropy checks for each instrument (LEPR/LEPROT, blood traits) |
| `feasibility_check.txt`, `feasibility_metabrain_panel.csv` | Instrument availability, checked before the follow-up analyses (no MS data used) |
| `meta_jak1_brain_ld_aware.csv` | Shows why the six GTEx tissue estimates cannot be pooled (one LD signal) |
| `coloc_blood_sdY.csv`, `coloc_maf_vs_sdy.csv` | Colocalization run two ways (sdY vs MAF) to check the method choice |
| `per_tissue_z.csv`, `brain_vs_blood_jak1_revised.csv` | Earlier, uncalibrated brain-vs-blood comparisons, superseded by `brain_vs_blood_calibrated.csv` |
| `mr_metabrain_jak1_singlesnp.csv` | Earlier copy of `mr_metabrain_jak1_cortex_singlesnp.csv` |
| `followup_log.txt`, `panel_coloc_log.txt`, `jak1_celltype_log.txt` | Console logs of the follow-up runs |
| `session_info.txt` | R and package versions |
