## Point (d): extend the MetaBrain re-analysis from JAK1 to JAK2, JAK3 and TYK2.
##
## Why this matters most for JAK2. GTEx returned two eQTL rows for JAK2 across
## all thirteen brain regions, so the original study could not test JAK2 in
## brain at all - a limitation named twice in the discussion. MetaBrain
## Cortex-EUR (n ~ 2,300-2,700) reports two conditionally independent JAK2
## cis signals, which makes a brain JAK2 MR possible for the first time.
##
## TYK2 is included because it is the positive control: it is the one JAK-family
## locus where the human pharmacology is settled (rs34536443 / P1104A, a partial
## loss-of-function allele, is protective for MS - see tyk2_p1104a_lookup.py).
## If the cis-eQTL MR at TYK2 points the other way, that calibrates how far any
## of these eQTL directions can be read as drug-effect directions.
##
## Source: https://eqtlgen.molgeniscloud.org/api/v2/metabrain_cis_eqtl_v2

suppressPackageStartupMessages({
  library(TwoSampleMR); library(ieugwasr); library(dplyr)
})

OUT <- "results"; dir.create(OUT, showWarnings = FALSE)
mb  <- read.csv("data/metabrain_jak_tyk2_raw.csv", stringsAsFactors = FALSE)

## ---- shared shaping (same conventions as metabrain_jak1.R) --------------
mb$rsid <- sapply(strsplit(mb$SNP, ":"), `[`, 3)
al      <- strsplit(mb$SNPAlleles, "/")
mb$a1   <- sapply(al, `[`, 1); mb$a2 <- sapply(al, `[`, 2)
mb$other_allele <- ifelse(mb$SNPEffectAllele == mb$a1, mb$a2, mb$a1)
stopifnot(all(mb$SNPEffectAllele == mb$a1 | mb$SNPEffectAllele == mb$a2))
mb$dist_kb <- round(abs(mb$SNPPos - mb$GenePos) / 1000)
mb$F_stat  <- (mb$MetaBeta / mb$MetaSE)^2
mb$palindromic <- paste0(mb$SNPEffectAllele, mb$other_allele) %in%
  c("AT", "TA", "CG", "GC")

## 1000G EUR frequencies, aligned to the MetaBrain effect allele, so
## harmonisation can resolve strand for any palindromic instrument.
af <- tryCatch(ieugwasr::afl2_rsid(unique(mb$rsid)),
               error = function(e) { message("afl2_rsid failed: ", e$message); NULL })
mb$eaf <- NA_real_
if (!is.null(af) && nrow(af) > 0) {
  i    <- match(mb$rsid, af$rsid)
  same <- toupper(af$alt[i]) == toupper(mb$SNPEffectAllele)
  flip <- toupper(af$ref[i]) == toupper(mb$SNPEffectAllele)
  ## Corrected 29 Nov 2026: afl2_rsid's AF.EUR matches the allele labelled `ref` (checked against MetaBrain's own
  ## frequencies and FinnGen R13), so the mapping below was swapped. No estimate changes: no palindromic
  ## instrument with usable frequencies was retained (see results/followup_deviations.txt).
  mb$eaf <- ifelse(same, 1 - af$AF.EUR[i], ifelse(flip, af$AF.EUR[i], NA_real_))
}

MS_N <- 115803; MS_CASE <- 47429; MS_CTRL <- 68374

## ---- one arm = one gene in one brain region -----------------------------
run_arm <- function(gene, region, label) {
  d <- mb[mb$GeneSymbol == gene & mb$Brainregion == region, ]
  if (!nrow(d)) return(NULL)
  d <- d[order(d$QTLRank), ]

  cat("\n==========", label, "(n =", max(d$MetaPN), ") ==========\n")
  print(d[, c("QTLRank", "rsid", "SNPPos", "dist_kb", "SNPEffectAllele",
              "other_allele", "eaf", "MetaBeta", "MetaSE", "MetaP",
              "MetaPN", "F_stat", "palindromic")], row.names = FALSE, digits = 4)

  exp_dat <- data.frame(
    SNP = d$rsid, beta.exposure = d$MetaBeta, se.exposure = d$MetaSE,
    effect_allele.exposure = d$SNPEffectAllele,
    other_allele.exposure  = d$other_allele,
    eaf.exposure = d$eaf, pval.exposure = d$MetaP,
    samplesize.exposure = d$MetaPN, exposure = label,
    id.exposure = gsub("[^A-Za-z0-9]+", "_", tolower(label)),
    mr_keep.exposure = TRUE, stringsAsFactors = FALSE)

  out_dat <- tryCatch(extract_outcome_data(snps = exp_dat$SNP, outcomes = "ieu-b-18"),
                      error = function(e) { message(e$message); NULL })
  if (is.null(out_dat) || !nrow(out_dat)) {
    cat("  none of", paste(exp_dat$SNP, collapse = ", "), "found in ieu-b-18\n")
    return(NULL)
  }
  miss <- setdiff(exp_dat$SNP, out_dat$SNP)
  if (length(miss)) cat("  missing from ieu-b-18:", paste(miss, collapse = ", "), "\n")

  dat <- harmonise_data(exp_dat, out_dat, action = 2)
  dat <- dat[dat$mr_keep, ]
  if (!nrow(dat)) { cat("  nothing survived harmonisation\n"); return(NULL) }
  cat("  usable instruments:", paste(dat$SNP, collapse = ", "), "\n")

  ## pairwise LD, so a multi-instrument IVW is only reported when the
  ## instruments are genuinely uncorrelated (MetaBrain ranks are
  ## *conditionally* independent, which is a weaker guarantee)
  maxr2 <- NA_real_
  if (nrow(dat) > 1) {
    ld <- tryCatch(ieugwasr::ld_matrix(dat$SNP, pop = "EUR"),
                   error = function(e) { message("ld_matrix: ", e$message); NULL })
    if (!is.null(ld)) {
      maxr2 <- max((ld^2)[upper.tri(ld^2)])
      cat("  max pairwise r2:", sprintf("%.4f", maxr2), "\n")
    }
  }

  ## Steiger. ieu-b-18 carries no allele frequencies, so borrow the 1000G EUR
  ## frequency attached to the exposure (both samples European). Approximation.
  dat$samplesize.outcome <- MS_N
  dat$ncase.outcome <- MS_CASE; dat$ncontrol.outcome <- MS_CTRL
  dat$prevalence.outcome <- 0.001
  dat$units.exposure <- "SD"; dat$units.outcome <- "log odds"
  if (all(is.na(dat$eaf.outcome))) dat$eaf.outcome <- dat$eaf.exposure
  st <- tryCatch(steiger_filtering(dat), error = function(e) NULL)
  if (!is.null(st))
    cat("  Steiger correct direction:", sum(st$steiger_dir), "/", nrow(st), "\n")

  res <- mr(dat, method_list = if (nrow(dat) > 1)
    c("mr_ivw", "mr_weighted_median") else "mr_wald_ratio")
  print(res[, c("method", "nsnp", "b", "se", "pval")], row.names = FALSE)

  het <- if (nrow(dat) > 2) tryCatch(mr_heterogeneity(dat), error = function(e) NULL) else NULL
  if (!is.null(het)) print(het[, c("method", "Q", "Q_df", "Q_pval")], row.names = FALSE)

  sing <- tryCatch(mr_singlesnp(dat), error = function(e) NULL)
  if (!is.null(sing) && nrow(dat) > 1) {
    cat("  per-instrument Wald ratios:\n")
    print(sing[!grepl("^All", sing$SNP), c("SNP", "b", "se", "p")],
          row.names = FALSE, digits = 4)
  }

  list(gene = gene, region = region, label = label, dat = dat, res = res,
       st = st, het = het, sing = sing, instruments = d, max_r2 = maxr2,
       eqtl_n = max(d$MetaPN))
}

arms <- list(
  run_arm("JAK2", "Cortex-EUR",     "JAK2 cortex expression (MetaBrain)"),
  run_arm("JAK2", "Cerebellum-EUR", "JAK2 cerebellum expression (MetaBrain)"),
  run_arm("JAK3", "Cortex-EUR",     "JAK3 cortex expression (MetaBrain)"),
  run_arm("JAK3", "Cerebellum-EUR", "JAK3 cerebellum expression (MetaBrain)"),
  run_arm("TYK2", "Cortex-EUR",     "TYK2 cortex expression (MetaBrain)"),
  run_arm("TYK2", "Cerebellum-EUR", "TYK2 cerebellum expression (MetaBrain)")
)
arms <- Filter(Negate(is.null), arms)

## ---- summary table ------------------------------------------------------
summ <- do.call(rbind, lapply(arms, function(a) {
  i <- if (any(a$res$method == "Inverse variance weighted"))
    which(a$res$method == "Inverse variance weighted")[1] else 1
  data.frame(
    gene = a$gene, region = a$region, eqtl_n = a$eqtl_n,
    n_snp = a$res$nsnp[i], method = a$res$method[i],
    max_r2 = a$max_r2,
    min_F = round(min(a$instruments$F_stat[a$instruments$rsid %in% a$dat$SNP]), 1),
    beta = a$res$b[i], se = a$res$se[i], pval = a$res$pval[i],
    OR = round(exp(a$res$b[i]), 4),
    steiger_ok = if (is.null(a$st)) NA else
      paste0(sum(a$st$steiger_dir), "/", nrow(a$st)),
    Q_pval = if (is.null(a$het)) NA_real_ else
      a$het$Q_pval[a$het$method == "Inverse variance weighted"][1],
    stringsAsFactors = FALSE)
}))
cat("\n\n=== MetaBrain brain MR, all isoforms -> MS ===\n")
print(summ, row.names = FALSE, digits = 4)

## ---- GTEx comparison for the isoforms the original study could test -----
## JAK3 cerebellum uses rs265548 in both panels, so it is a like-for-like
## check on the same variant at 2.4x the eQTL sample size.
gtex_j3 <- read.csv(file.path(OUT, "mr_jak3_brain_wald.csv"), stringsAsFactors = FALSE)
cat("\n=== JAK3: GTEx vs MetaBrain ===\n")
print(gtex_j3[, c("exposure", "nsnp", "b", "se", "pval")], row.names = FALSE, digits = 4)
print(summ[summ$gene == "JAK3", c("region", "eqtl_n", "n_snp", "beta", "se", "pval")],
      row.names = FALSE, digits = 4)

gtex_tyk2 <- read.csv(file.path(OUT, "mr_tyk2_brain.csv"), stringsAsFactors = FALSE)
cat("\n=== TYK2: GTEx vs MetaBrain ===\n")
print(gtex_tyk2[, c("tissue", "nsnp", "b", "se", "pval")], row.names = FALSE, digits = 4)
print(summ[summ$gene == "TYK2", c("region", "eqtl_n", "n_snp", "beta", "se", "pval")],
      row.names = FALSE, digits = 4)

## ---- write out ----------------------------------------------------------
write.csv(summ, file.path(OUT, "mr_metabrain_isoforms.csv"), row.names = FALSE)
write.csv(do.call(rbind, lapply(arms, function(a)
  cbind(gene = a$gene, region = a$region, a$instruments[
    , c("QTLRank", "rsid", "SNPPos", "dist_kb", "SNPEffectAllele",
        "other_allele", "eaf", "MetaBeta", "MetaSE", "MetaP", "MetaPN",
        "F_stat", "palindromic")]))),
  file.path(OUT, "metabrain_isoform_instruments.csv"), row.names = FALSE)
write.csv(do.call(rbind, lapply(arms, function(a) cbind(arm = a$label, a$res))),
          file.path(OUT, "mr_metabrain_isoforms_full.csv"), row.names = FALSE)
cat("\nwritten to", OUT, "\n")