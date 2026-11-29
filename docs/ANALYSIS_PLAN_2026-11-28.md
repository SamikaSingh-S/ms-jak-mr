# Pre-registration draft: follow-up analyses for the JAK–MS Mendelian randomization study

**Status:** DRAFT, not yet registered. Register on OSF Registries (template: "Secondary data preregistration") **before** any of the analyses below are run.
**Prepared:** 28 Nov 2026. **Author:** Samika Singh (mentor: Dr. Asia Hoile).

## 0. What has already been seen (transparency statement)
- Already analysed and known to the author: JAK1/JAK2/JAK3 (and TYK2) expression → MS in the IMSGC 2019 GWAS (OpenGWAS `ieu-b-18`), using GTEx brain, eQTLGen blood and MetaBrain cortex/cerebellum instruments, including MetaBrain colocalization.
- **Not yet looked at:**
  - any JAK1 association in FinnGen DF13 or UK Biobank;
  - any MS association for the known-drug panel genes below;
  - TYK2 protein-QTL MR;
  - cell-type eQTL results;
  - MS severity results.

  The exposure-side feasibility check (`feasibility_check.R`, 28 Nov 2026) queried instrument availability and outcome-dataset sizes only, never an MS association.

## 1. Questions and hypotheses

**H1 – Replication (confirmatory).** Genetically higher JAK1 expression is associated with lower MS risk in MS data independent of IMSGC 2019.
- Exposure (fixed in advance): the two in-gene MetaBrain JAK1 signals, rs2230588 (Cortex-EUR, β_exp = 0.665 per SD) and rs1390956 (Cerebellum-EUR, β_exp = 0.450 per SD), r² = 0.045.
- Outcome: inverse-variance meta-analysis of FinnGen DF13 `G6_MS` and UK Biobank (`ukb-b-17670`).
- Test: fixed-effect IVW of the two Wald ratios. Two-sided α = 0.05.
- **Supported** if β < 0 and p < 0.05. **Not supported** if p ≥ 0.05 or β > 0. Also reported: the estimate's 95% CI and its heterogeneity with the IMSGC estimate (Cochran's Q).
- Power: with about 3,000 FinnGen + 1,679 UKB cases, about 0.9 for OR 0.895 per SD and about 0.65–0.7 for OR 0.92. These are optimistic by roughly 20% because of imputation losses, so a null result will be called **inconclusive** unless the upper 95% CI bound excludes OR 0.95.

**H2 – Known-drug calibration panel (primary descriptive).** For genes whose drug effect on MS is known, does expression-based MR (same pipeline, IMSGC 2019 outcome) point in the direction the drug implies?

| Gene | Drug / genetic evidence | Expected sign of β (per SD higher expression) |
|---|---|---|
| TYK2 | P1104A loss-of-function protective; deucravacitinib (TYK2 inhibitor) | + (higher expression → higher risk) |
| TNFRSF1A | anti-TNF worsens MS; risk allele rs1800693 mimics TNF blockade | − |
| IFNAR1, IFNAR2 | interferon-β (receptor agonist) is protective | − |
| ITGA4 | natalizumab (blocks α4-integrin) is protective | + |
| IL2RA | daclizumab (blocks CD25) is protective | + |
| S1PR1 | fingolimod/siponimod (functional antagonists) are protective | + |
| CD52, MS4A1 | depleting antibodies; expression level is a poor analogue | exploratory only, no expected sign |

- Tissues: eQTLGen blood (cis top hits) and MetaBrain Cortex-EUR (conditionally independent signals), analysed separately.
- A gene–tissue result is **informative** if p < 0.05, and is then scored **concordant** or **discordant** with the expected sign.
- Decision rule: if fewer than half of the informative results are concordant, the paper concludes that expression-based MR direction is unreliable for MS drug targets.
- The panel is small (7 primary genes), so this is illustrative, not a precise accuracy estimate. That will be stated.

**H3 – Protein-level TYK2 (exploratory).** Direction of TYK2 plasma pQTL MR (OpenGWAS `prot-a-3127`, Sun 2018; `prot-c-5260_80_3`, Suhre 2019) compared with P1104A.

**H4 – Cell type (exploratory).** JAK1 cis-eQTLs in eight brain cell types (Bryois et al. 2022, Zenodo) and, if available, immune-cell types. MR and colocalization per cell type. PP.H4 > 0.8 = strong; 0.5–0.8 = moderate.

**H5 – MS severity (exploratory).** JAK1 instruments vs. the age-related MS severity score (IMSGC 2023, 12,584 cases), if summary statistics can be downloaded. Detectable effect at 80% power is about 0.05 SD of ARMSS per SD of expression.

## 2. Analysis rules fixed in advance
- Harmonization: TwoSampleMR `harmonise_data(action = 2)`. Palindromic variants with MAF > 0.42 are dropped. LD proxies at r² ≥ 0.8 (EUR) are allowed if the instrument is missing.
- Single instrument → Wald ratio; ≥2 → IVW (fixed effects), with weighted median and MR-Egger as sensitivity analyses when ≥3.
- Effects are per SD of expression (MetaBrain and eQTLGen betas are per SD), reported as OR per SD.
- Steiger filtering is reported for every instrument; instruments failing Steiger are flagged, not removed.
- Multiple testing: H1 is the only confirmatory test (α = 0.05). H2 is descriptive. H3–H5 are exploratory and labelled as such.
- All code is committed to the repository before the outcome data are queried. Results are written to `results/` with a session log.

## 3. How results will be used in the paper
- Whatever the outcome, H1 and H2 are reported in full, including nulls and discordant genes.
- **If H1 is supported:** JAK1 is described as a replicated association, still not as evidence for or against inhibition.
- **If H1 is not supported or is inconclusive:** the JAK1 association is described as unreplicated.
- **If H2 shows poor concordance:** the paper's main message becomes the calibration result, with JAK1 as the worked example.

## 4. Data access steps (for the author)
1. FinnGen DF13: fill in the access form at https://www.finngen.fi/access_results (free; download instructions arrive by email). Download only `G6_MS`.
2. IMSGC 2023 severity summary statistics: check the IMSGC website download.
3. Bryois et al. 2022 brain cell-type eQTLs: Zenodo (https://zenodo.org/records/6104982).

## 5. Deviations
Any change after registration (an instrument missing, a dataset unavailable) will be recorded with its reason in a deviations log and reported in the paper.
