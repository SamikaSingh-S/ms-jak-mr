# Redo the JAK1 brain MR using MetaBrain instead of GTEx.
##
## Why: GTEx brain (n = 114-209) yields exactly one signal at JAK1, so every
## "tissue" estimate in the original notebook is the same variant seen six
## times (r = 0.86-0.997). MetaBrain Cortex-EUR has n = 2,681 and reports five
## conditionally independent cis signals, which makes a genuine multi-
## instrument MR possible for the first time.
##
## Source: https://eqtlgen.molgeniscloud.org/api/v2/metabrain_cis_eqtl_v2
## (the public top-effects table behind https://www.metabrain.nl/cis-eqtls.html)

suppressPackageStartupMessages({
  library(TwoSampleMR); library(ieugwasr); library(dplyr)
})

OUT <- "results"; dir.create(OUT, showWarnings = FALSE)
mb  <- read.csv("data/metabrain_jak_tyk2_raw.csv", stringsAsFactors = FALSE)

## ---- 1. shape MetaBrain into TwoSampleMR exposure format ----------------
## SNP id is "chr:pos:rsid:A_B"; SNPAlleles is "A/B"; SNPEffectAllele names
## which of the two the beta refers to.
mb$rsid <- sapply(strsplit(mb$SNP, ":"), `[`, 3)
al      <- strsplit(mb$SNPAlleles, "/")
mb$a1   <- sapply(al, `[`, 1); mb$a2 <- sapply(al, `[`, 2)
mb$other_allele <- ifelse(mb$SNPEffectAllele == mb$a1, mb$a2, mb$a1)
stopifnot(mb$SNPEffectAllele %in% c(mb$a1, mb$a2))

## Distance from the TSS. MetaBrain's cis window is 1 Mb, so some "cis"
## signals sit ~800 kb away and are far more likely to be pleiotropic.
## NB GenePos is the TSS and JAK1 is on the minus strand, so its TSS is the
## *higher* coordinate (GRCh38 chr1:64,833,227-65,067,012). A 250 kb cut
## therefore separates exactly the SNPs inside the gene body from those
## outside it.
mb$dist_kb <- round(abs(mb$SNPPos - mb$GenePos) / 1000)
TIGHT_KB <- 250

jak1 <- mb[mb$GeneSymbol == "JAK1" & mb$Brainregion == "Cortex-EUR", ]
jak1 <- jak1[order(jak1$QTLRank), ]

cat("=== MetaBrain JAK1 Cortex-EUR instruments (n =", max(jak1$MetaPN), ") ===\n")
print(jak1[, c("QTLRank", "rsid", "SNPPos", "dist_kb", "SNPEffectAllele",
               "other_allele", "MetaBeta", "MetaSE", "MetaP", "MetaPN")],
      row.names = FALSE)

## F-statistic per instrument
jak1$F_stat <- (jak1$MetaBeta / jak1$MetaSE)^2
cat("\nF-statistics:", paste(sprintf("%s=%.0f", jak1$rsid, jak1$F_stat),
                             collapse = "  "), "\n")

## ---- 2. are they actually independent? ----------------------------------
ld <- tryCatch(ieugwasr::ld_matrix(jak1$rsid, pop = "EUR"),
               error = function(e) { message("ld_matrix failed: ", e$message); NULL })
if (!is.null(ld)) {
  r2 <- ld^2
  cat("\n=== pairwise r2 among MetaBrain instruments ===\n")
  print(round(r2, 4))
  cat("max off-diagonal r2:", sprintf("%.4f", max(r2[upper.tri(r2)])), "\n")
  cat("(GTEx equivalent was 0.74-0.995)\n")
}

## ---- 3. allele frequencies, so palindromic SNPs can be harmonised -------
af <- tryCatch(ieugwasr::afl2_rsid(jak1$rsid),
               error = function(e) { message("afl2_rsid failed: ", e$message); NULL })
jak1$eaf <- NA_real_
if (!is.null(af) && nrow(af) > 0) {
  i <- match(jak1$rsid, af$rsid)
  # afl2 reports AF for its own ref/alt; align to the MetaBrain effect allele
  same <- toupper(af$alt[i]) == toupper(jak1$SNPEffectAllele)
  flip <- toupper(af$ref[i]) == toupper(jak1$SNPEffectAllele)
  ## Corrected 29 Nov 2026: afl2_rsid's AF.EUR matches the allele labelled `ref` (checked against MetaBrain's own
  ## frequencies and FinnGen R13), so the mapping below was swapped. No estimate changes: no palindromic
  ## instrument with usable frequencies was retained (see results/followup_deviations.txt).
  jak1$eaf <- ifelse(same, 1 - af$AF.EUR[i], ifelse(flip, af$AF.EUR[i], NA_real_))
}
cat("\nEAF resolved for", sum(!is.na(jak1$eaf)), "of", nrow(jak1), "instruments\n")
jak1$palindromic <- paste0(jak1$SNPEffectAllele, jak1$other_allele) %in%
  c("AT", "TA", "CG", "GC")
cat("palindromic:", paste(jak1$rsid[jak1$palindromic], collapse = ", "), "\n")

exp_dat <- data.frame(
  SNP = jak1$rsid, beta.exposure = jak1$MetaBeta, se.exposure = jak1$MetaSE,
  effect_allele.exposure = jak1$SNPEffectAllele,
  other_allele.exposure  = jak1$other_allele,
  eaf.exposure = jak1$eaf, pval.exposure = jak1$MetaP,
  samplesize.exposure = jak1$MetaPN,
  exposure = "JAK1 cortex expression (MetaBrain)",
  id.exposure = "metabrain_jak1_cortex",
  mr_keep.exposure = TRUE, qtl_rank = jak1$QTLRank, dist_kb = jak1$dist_kb,
  stringsAsFactors = FALSE
)

## ---- 4. outcome: IMSGC 2019 MS GWAS -------------------------------------
out_dat <- extract_outcome_data(snps = exp_dat$SNP, outcomes = "ieu-b-18")
cat("\nfound in ieu-b-18:", nrow(out_dat), "of", nrow(exp_dat), "->",
    paste(out_dat$SNP, collapse = ", "), "\n")
missing <- setdiff(exp_dat$SNP, out_dat$SNP)
if (length(missing)) cat("MISSING from outcome:", paste(missing, collapse = ", "), "\n")

dat <- harmonise_data(exp_dat, out_dat, action = 2)
cat("\nharmonised rows:", nrow(dat), "| mr_keep TRUE:", sum(dat$mr_keep), "\n")
if (any(!dat$mr_keep))
  cat("dropped by harmonisation:",
      paste(dat$SNP[!dat$mr_keep], collapse = ", "), "\n")

## ---- 5. Steiger filtering ------------------------------------------------
dat$samplesize.outcome <- 115803        # 47,429 cases + 68,374 controls
dat$ncase.outcome <- 47429; dat$ncontrol.outcome <- 68374
dat$units.exposure <- "SD"; dat$units.outcome <- "log odds"
dat$prevalence.outcome <- 0.001
## ieu-b-18 carries no allele frequencies (0/285 non-NA eaf), so Steiger
## cannot derive rsq.outcome. Both samples are European, so borrow the 1000G
## EUR frequency already attached to the exposure. Documented approximation.
if (all(is.na(dat$eaf.outcome))) {
  dat$eaf.outcome <- dat$eaf.exposure
  cat("\nnote: eaf.outcome filled from 1000G EUR (ieu-b-18 supplies none)\n")
}
st <- tryCatch(steiger_filtering(dat), error = function(e) { message(e$message); NULL })
if (!is.null(st)) {
  cat("\n=== Steiger ===\n")
  print(st[, c("SNP", "rsq.exposure", "rsq.outcome", "steiger_dir", "steiger_pval")],
        row.names = FALSE)
}

## ---- 6. MR: primary = all independent instruments -----------------------
res <- mr(dat, method_list = c("mr_ivw", "mr_egger_regression",
                               "mr_weighted_median", "mr_weighted_mode",
                               "mr_wald_ratio"))
cat("\n=== MR: JAK1 cortex (MetaBrain) -> MS ===\n")
print(res[, c("method", "nsnp", "b", "se", "pval")], row.names = FALSE)

cat("\n=== per-instrument Wald ratios ===\n")
sing <- mr_singlesnp(dat)
print(sing[, c("SNP", "b", "se", "p")], row.names = FALSE)

cat("\n=== heterogeneity / pleiotropy ===\n")
het <- tryCatch(mr_heterogeneity(dat), error = function(e) NULL)
if (!is.null(het)) print(het[, c("method", "Q", "Q_df", "Q_pval")], row.names = FALSE)
plt <- tryCatch(mr_pleiotropy_test(dat), error = function(e) NULL)
if (!is.null(plt)) print(plt[, c("egger_intercept", "se", "pval")], row.names = FALSE)

## ---- 6b. leave-one-out --------------------------------------------------
cat("\n=== leave-one-out (IVW) ===\n")
loo <- tryCatch(mr_leaveoneout(dat), error = function(e) NULL)
if (!is.null(loo)) print(loo[, c("SNP", "b", "se", "p")], row.names = FALSE)

## ---- 7. sensitivity: tight cis only -------------------------------------
## rs1937461 (~800 kb) and rs10493377 (~350 kb) fall outside the JAK1 gene
## body, near LEPR/LEPROT and PDE4B; a distal "cis" eQTL is a classic
## exclusion-restriction risk. Restrict to signals within the gene.
tight_snps <- exp_dat$SNP[exp_dat$dist_kb <= TIGHT_KB]
tight <- dat[dat$SNP %in% tight_snps & dat$mr_keep, ]
cat("\n=== sensitivity: tight cis (<=", TIGHT_KB, "kb from TSS) ===\n")
cat("candidates:", paste(tight_snps, collapse = ", "),
    "| usable after harmonisation:", nrow(tight), "\n")
res_t <- NULL
if (nrow(tight) >= 1) {
  res_t <- tryCatch(mr(tight, method_list = if (nrow(tight) > 1)
    c("mr_ivw", "mr_weighted_median") else "mr_wald_ratio"),
    error = function(e) NULL)
  if (!is.null(res_t) && nrow(res_t) > 0)
    print(res_t[, c("method", "nsnp", "b", "se", "pval")], row.names = FALSE)
}

## ---- 7b. sensitivity: marginally LD-pruned ------------------------------
## MetaBrain's ranks are *conditionally* independent, but rs12093269 still
## sits at r2 = 0.45 with the lead SNP. Two problems follow: IVW assumes
## independence, and MetaBrain's rank>=2 betas are conditional estimates
## while the MS GWAS betas are marginal - mixing the two biases the ratio.
## rs12093269 is also the heterogeneity outlier. Drop anything at r2 > 0.05
## against the lead and re-run on genuinely uncorrelated instruments.
res_p <- NULL
if (!is.null(ld)) {
  r2lead <- r2[, grep("^rs2230588", colnames(r2))[1]]
  keep   <- sapply(strsplit(names(r2lead), "_"), `[`, 1)[r2lead < 0.05]
  keep   <- unique(c("rs2230588", keep))
  pruned <- dat[dat$SNP %in% keep & dat$mr_keep, ]
  cat("\n=== sensitivity: marginally independent (r2 < 0.05 vs lead) ===\n")
  cat("kept:", paste(pruned$SNP, collapse = ", "), "\n")
  if (nrow(pruned) > 1) {
    res_p <- tryCatch(mr(pruned, method_list = c("mr_ivw", "mr_weighted_median")),
                      error = function(e) NULL)
    if (!is.null(res_p)) print(res_p[, c("method", "nsnp", "b", "se", "pval")],
                               row.names = FALSE)
    hp <- tryCatch(mr_heterogeneity(pruned), error = function(e) NULL)
    if (!is.null(hp)) print(hp[, c("method", "Q", "Q_df", "Q_pval")], row.names = FALSE)
  }
}

## ---- 8. cerebellum, as a second region ----------------------------------
cb <- mb[mb$GeneSymbol == "JAK1" & mb$Brainregion == "Cerebellum-EUR", ]
exp_cb <- data.frame(
  SNP = cb$rsid, beta.exposure = cb$MetaBeta, se.exposure = cb$MetaSE,
  effect_allele.exposure = cb$SNPEffectAllele,
  other_allele.exposure = cb$other_allele, eaf.exposure = NA_real_,
  pval.exposure = cb$MetaP, samplesize.exposure = cb$MetaPN,
  exposure = "JAK1 cerebellum expression (MetaBrain)",
  id.exposure = "metabrain_jak1_cb", mr_keep.exposure = TRUE,
  stringsAsFactors = FALSE)
out_cb <- extract_outcome_data(snps = exp_cb$SNP, outcomes = "ieu-b-18")
dat_cb <- harmonise_data(exp_cb, out_cb, action = 2)
cat("\n=== MR: JAK1 cerebellum (MetaBrain, n =", max(cb$MetaPN), ") ===\n")
if (sum(dat_cb$mr_keep) > 0) {
  res_cb <- mr(dat_cb, method_list = if (sum(dat_cb$mr_keep) > 1)
    c("mr_ivw") else "mr_wald_ratio")
  print(res_cb[, c("method", "nsnp", "b", "se", "pval")], row.names = FALSE)
} else {
  cat("no usable instruments after harmonisation (",
      paste(dat_cb$SNP, collapse = ", "), ")\n")
  res_cb <- NULL
}

## ---- 9. side-by-side with the GTEx-based result -------------------------
g <- function(r, m) if (is.null(r)) rep(NA_real_, 3) else {
  i <- which(r$method == m)[1]; if (is.na(i)) rep(NA_real_, 3) else
    c(r$b[i], r$se[i], r$pval[i]) }
row <- function(src, n, en, v) data.frame(source = src, n_snp = n, eqtl_n = en,
  beta = v[1], se = v[2], pval = v[3], stringsAsFactors = FALSE)

# GTEx reference values carried over from the notebook (Section B). The naive
# pool is reported only to be rejected; the single best instrument is the
# defensible GTEx headline and is reused by the z-tests in step 11.
best_gtex_b  <- -0.0887982718   # rs2780818, Brain_Cerebellum
best_gtex_se <-  0.0247561475
best_gtex_p  <-  3.346095e-04

comparison <- rbind(
  row("GTEx brain, naive IVW over 6 tissue estimates", 6, "114-209",
      c(-0.121318255, 0.015697418, 1.087797e-14)),
  row("GTEx brain, single best instrument (rs2780818)", 1, "209",
      c(best_gtex_b, best_gtex_se, best_gtex_p)),
  row("MetaBrain cortex, IVW (all independent signals)",
      res$nsnp[res$method == "Inverse variance weighted"][1], "2681",
      g(res, "Inverse variance weighted")),
  row("MetaBrain cortex, weighted median",
      res$nsnp[res$method == "Weighted median"][1], "2681",
      g(res, "Weighted median")),
  row("MetaBrain cortex, MR-Egger",
      res$nsnp[res$method == "MR Egger"][1], "2681", g(res, "MR Egger")),
  row("MetaBrain cortex, tight cis only (in gene body)",
      if (!is.null(res_t)) res_t$nsnp[1] else NA, "2681",
      g(res_t, "Inverse variance weighted")),
  row("MetaBrain cortex, marginally independent (r2<0.05)",
      if (!is.null(res_p)) res_p$nsnp[1] else NA, "2681",
      g(res_p, "Inverse variance weighted")),
  row("MetaBrain cortex, lead SNP alone (rs2230588)", 1, "2681",
      c(sing$b[sing$SNP == "rs2230588"], sing$se[sing$SNP == "rs2230588"],
        sing$p[sing$SNP == "rs2230588"])),
  row("MetaBrain cerebellum",
      if (!is.null(res_cb)) res_cb$nsnp[1] else NA, "445-492",
      if (is.null(res_cb)) rep(NA_real_, 3) else
        c(res_cb$b[1], res_cb$se[1], res_cb$pval[1]))
)
comparison$OR_per_SD <- round(exp(comparison$beta), 4)
cat("\n=== GTEx vs MetaBrain: JAK1 brain expression -> MS ===\n")
print(comparison, row.names = FALSE, digits = 4)

## ---- 10. write everything out -------------------------------------------
write.csv(jak1,   file.path(OUT, "metabrain_jak1_cortex_instruments.csv"), row.names = FALSE)
write.csv(res,    file.path(OUT, "mr_metabrain_jak1_cortex.csv"), row.names = FALSE)
write.csv(sing,   file.path(OUT, "mr_metabrain_jak1_cortex_singlesnp.csv"), row.names = FALSE)
write.csv(dat,    file.path(OUT, "metabrain_jak1_harmonised.csv"), row.names = FALSE)
write.csv(comparison, file.path(OUT, "metabrain_vs_gtex_jak1.csv"), row.names = FALSE)
if (!is.null(res_cb)) write.csv(res_cb, file.path(OUT, "mr_metabrain_jak1_cerebellum.csv"), row.names = FALSE)
if (!is.null(res_p))  write.csv(res_p,  file.path(OUT, "mr_metabrain_jak1_ldpruned.csv"), row.names = FALSE)
if (!is.null(res_t))  write.csv(res_t,  file.path(OUT, "mr_metabrain_jak1_tightcis.csv"), row.names = FALSE)
if (!is.null(loo))    write.csv(loo,    file.path(OUT, "mr_metabrain_jak1_leaveoneout.csv"), row.names = FALSE)
if (!is.null(st))     write.csv(st,     file.path(OUT, "metabrain_jak1_steiger.csv"), row.names = FALSE)
if (!is.null(ld))  write.csv(round(ld^2, 4), file.path(OUT, "metabrain_jak1_ld_r2.csv"))
if (!is.null(het)) write.csv(het, file.path(OUT, "mr_metabrain_jak1_heterogeneity.csv"), row.names = FALSE)

## ---- 11. brain-vs-blood z-test, rebuilt without the pooled estimate ------
## The paper's CNS-specificity test compares blood against a fixed-effect pool
## of six GTEx tissue estimates. Section B showed that pool is invalid (six
## estimates from four SNPs at r = 0.86-0.997), so the comparison has to be
## rebuilt on brain estimates that are actually single, well-defined numbers.
blood_f <- file.path(OUT, "mr_blood_jak1.csv")
if (file.exists(blood_f)) {
  blood <- read.csv(blood_f, stringsAsFactors = FALSE)[1, ]
  zrow <- function(label, b, se, n) {
    d <- b - blood$b
    s <- sqrt(se^2 + blood$se^2)
    data.frame(brain_arm = label, n_snp = n, beta_brain = b, se_brain = se,
               beta_blood = blood$b, se_blood = blood$se,
               z = d / s, p = 2 * pnorm(-abs(d / s)),
               blood_over_brain = abs(blood$b / b), stringsAsFactors = FALSE)
  }
  brain_vs_blood <- do.call(rbind, Filter(Negate(is.null), list(
    zrow("GTEx single best instrument (rs2780818, cerebellum)",
         best_gtex_b, best_gtex_se, 1),
    if (!is.null(res_p)) zrow("MetaBrain cortex, r2 < 0.05 pruned",
                              res_p$b[1], res_p$se[1], res_p$nsnp[1]),
    zrow("MetaBrain cortex, IVW all independent signals",
         res$b[res$method == "Inverse variance weighted"][1],
         res$se[res$method == "Inverse variance weighted"][1],
         res$nsnp[res$method == "Inverse variance weighted"][1]),
    if (!is.null(res_cb)) zrow("MetaBrain cerebellum",
                               res_cb$b[1], res_cb$se[1], res_cb$nsnp[1])
  )))
  cat("\n=== brain vs blood, pooled estimate replaced ===\n")
  print(brain_vs_blood, row.names = FALSE, digits = 4)
  write.csv(brain_vs_blood, file.path(OUT, "brain_vs_blood_jak1_revised.csv"),
            row.names = FALSE)
} else {
  message("skipped step 11: ", blood_f, " not found (run the notebook first)")
}

cat("\nwritten to", OUT, "\n")
