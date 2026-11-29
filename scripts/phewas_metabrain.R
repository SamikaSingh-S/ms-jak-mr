## Point (c): rebuild the phenome-wide / comorbidity arm on MetaBrain instruments.
##
## Why. The original confirmatory stage was 24 single-instrument Wald ratios
## built from four GTEx lead SNPs that are correlated at r = 0.86-0.997, so the
## "six tissues" were really one signal counted six times and no pleiotropy or
## heterogeneity check was possible. The three marginally independent MetaBrain
## JAK1 instruments (rs2230588, rs1937461, rs10493377; max pairwise r2 = 0.0024)
## support genuine multi-instrument IVW with Cochran's Q and an Egger intercept.
##
## Three stages:
##   1. fresh phewas() screen on the MetaBrain instruments (two of the three
##      were never screened - they are not GTEx lead variants)
##   2. confirmatory MR against the four UK Biobank traits the original screen
##      surfaced
##   3. candidate comorbidity MR against the four pre-specified conditions
##
## Correction: eight outcomes are tested on one instrument set, so the
## Bonferroni threshold is 0.05/8 = 0.00625. The original 0.05/24 corrected for
## tissue labels that were not independent tests.

suppressPackageStartupMessages({
  library(TwoSampleMR); library(ieugwasr); library(dplyr)
})

OUT <- "results"; dir.create(OUT, showWarnings = FALSE)
mb  <- read.csv("data/metabrain_jak_tyk2_raw.csv", stringsAsFactors = FALSE)

## ---- instruments ---------------------------------------------------------
## Same shaping as metabrain_jak1.R. The pruned JAK1 set is the one carried
## forward: rs12093269 sits at r2 = 0.45 with the lead and is the heterogeneity
## outlier in the MS analysis, so it is excluded here for the same reason.
PRUNED_JAK1 <- c("rs2230588", "rs1937461", "rs10493377")

mb$rsid <- sapply(strsplit(mb$SNP, ":"), `[`, 3)
al      <- strsplit(mb$SNPAlleles, "/")
mb$a1   <- sapply(al, `[`, 1); mb$a2 <- sapply(al, `[`, 2)
mb$other_allele <- ifelse(mb$SNPEffectAllele == mb$a1, mb$a2, mb$a1)

af <- tryCatch(ieugwasr::afl2_rsid(unique(mb$rsid)), error = function(e) NULL)
mb$eaf <- NA_real_
if (!is.null(af) && nrow(af) > 0) {
  i    <- match(mb$rsid, af$rsid)
  same <- toupper(af$alt[i]) == toupper(mb$SNPEffectAllele)
  flip <- toupper(af$ref[i]) == toupper(mb$SNPEffectAllele)
  mb$eaf <- ifelse(same, af$AF.EUR[i], ifelse(flip, 1 - af$AF.EUR[i], NA_real_))
}

as_exposure <- function(d, label, id) data.frame(
  SNP = d$rsid, beta.exposure = d$MetaBeta, se.exposure = d$MetaSE,
  effect_allele.exposure = d$SNPEffectAllele,
  other_allele.exposure = d$other_allele, eaf.exposure = d$eaf,
  pval.exposure = d$MetaP, samplesize.exposure = d$MetaPN,
  exposure = label, id.exposure = id, mr_keep.exposure = TRUE,
  stringsAsFactors = FALSE)

jak1_exp <- as_exposure(
  mb[mb$GeneSymbol == "JAK1" & mb$Brainregion == "Cortex-EUR" &
     mb$rsid %in% PRUNED_JAK1, ],
  "JAK1 cortex expression (MetaBrain)", "mb_jak1_cortex")
jak3_exp <- as_exposure(
  mb[mb$GeneSymbol == "JAK3" & mb$Brainregion == "Cortex-EUR", ],
  "JAK3 cortex expression (MetaBrain)", "mb_jak3_cortex")

cat("JAK1 instruments:", paste(jak1_exp$SNP, collapse = ", "), "\n")
cat("JAK3 instruments:", paste(jak3_exp$SNP, collapse = ", "), "\n")

## ---- stage 1: fresh phenome-wide screen ---------------------------------
## rs2230588 was the GTEx frontal cortex BA9 lead and was in the original
## screen; rs1937461 and rs10493377 are new and have never been screened.
cat("\n=== stage 1: phenome-wide screen, p < 1e-5 ===\n")
ph <- tryCatch(ieugwasr::phewas(variants = PRUNED_JAK1, pval = 1e-5),
               error = function(e) { message("phewas failed: ", e$message); NULL })
if (!is.null(ph) && nrow(ph)) {
  ph$source <- sub("-.*$", "", ph$id)
  cat("associations:", nrow(ph), "across", length(unique(ph$id)), "datasets\n")
  print(table(ph$rsid, ph$source))
  imaging <- grepl("ukb-b|IDP|dMRI|FA |MD |weighted-mean|tract", ph$trait,
                   ignore.case = TRUE) |
             grepl("Mean (FA|MD|MO|L1|L2|L3|ICVF|OD|ISOVF)", ph$trait)
  cat("\nbrain imaging-derived phenotypes:", sum(imaging), "\n")
  cat("non-imaging:", sum(!imaging), "\n")
  nonimg <- ph[!imaging, ]
  if (nrow(nonimg)) {
    cat("\n--- non-imaging associations ---\n")
    print(nonimg[order(nonimg$p),
                 c("rsid", "id", "trait", "beta", "se", "p")],
          row.names = FALSE, digits = 3)
  }
  cat("\nFinnGen hits:", sum(grepl("^finn", ph$id)), "\n")
  write.csv(ph, file.path(OUT, "phewas_metabrain_raw.csv"), row.names = FALSE)
}

## ---- stages 2 and 3: multi-instrument MR against each outcome -----------
outcomes <- rbind(
  data.frame(stage = "confirmatory", id = "ukb-d-30210_irnt", trait = "Eosinophil percentage"),
  data.frame(stage = "confirmatory", id = "ukb-d-30090_irnt", trait = "Platelet crit"),
  data.frame(stage = "confirmatory", id = "ukb-d-30080_irnt", trait = "Platelet count"),
  data.frame(stage = "confirmatory", id = "ukb-a-126",        trait = "Lansoprazole use"),
  data.frame(stage = "comorbidity",  id = "ebi-a-GCST90013534", trait = "Rheumatoid arthritis"),
  data.frame(stage = "comorbidity",  id = "finn-b-K11_IBD",     trait = "Inflammatory bowel disease"),
  data.frame(stage = "comorbidity",  id = "finn-b-E4_DM1",      trait = "Type 1 diabetes"),
  data.frame(stage = "comorbidity",  id = "ieu-b-102",          trait = "Major depressive disorder")
)
BONF <- 0.05 / nrow(outcomes)

run_outcome <- function(exp_dat, gene, row) {
  od <- tryCatch(extract_outcome_data(snps = exp_dat$SNP, outcomes = row$id),
                 error = function(e) { message(e$message); NULL })
  if (is.null(od) || !nrow(od)) {
    cat("  ", gene, "->", row$trait, ": no overlapping variant\n"); return(NULL)
  }
  dat <- harmonise_data(exp_dat, od, action = 2)
  dat <- dat[dat$mr_keep, ]
  if (!nrow(dat)) { cat("  ", gene, "->", row$trait, ": nothing harmonised\n"); return(NULL) }

  res <- mr(dat, method_list = if (nrow(dat) > 1)
    c("mr_ivw", "mr_weighted_median") else "mr_wald_ratio")
  i <- 1
  het <- if (nrow(dat) > 1) tryCatch(mr_heterogeneity(dat), error = function(e) NULL) else NULL
  plt <- if (nrow(dat) > 2) tryCatch(mr_pleiotropy_test(dat), error = function(e) NULL) else NULL

  data.frame(
    gene = gene, stage = row$stage, outcome = row$trait, outcome_id = row$id,
    nsnp = res$nsnp[i], method = res$method[i],
    beta = res$b[i], se = res$se[i], pval = res$pval[i],
    beta_wmedian = if (any(res$method == "Weighted median"))
      res$b[res$method == "Weighted median"][1] else NA_real_,
    pval_wmedian = if (any(res$method == "Weighted median"))
      res$pval[res$method == "Weighted median"][1] else NA_real_,
    Q_pval = if (is.null(het)) NA_real_ else
      het$Q_pval[het$method == "Inverse variance weighted"][1],
    egger_intercept = if (is.null(plt)) NA_real_ else plt$egger_intercept[1],
    egger_int_pval  = if (is.null(plt)) NA_real_ else plt$pval[1],
    survives_bonferroni = res$pval[i] < BONF,
    stringsAsFactors = FALSE)
}

cat("\n=== stages 2-3: MR against", nrow(outcomes), "outcomes",
    "(Bonferroni p <", signif(BONF, 3), ") ===\n")
tab <- do.call(rbind, c(
  lapply(seq_len(nrow(outcomes)), function(k) run_outcome(jak1_exp, "JAK1", outcomes[k, ])),
  lapply(seq_len(nrow(outcomes)), function(k) run_outcome(jak3_exp, "JAK3", outcomes[k, ]))
))

cat("\n")
print(tab[, c("gene", "stage", "outcome", "nsnp", "beta", "se", "pval",
              "Q_pval", "egger_int_pval", "survives_bonferroni")],
      row.names = FALSE, digits = 3)

## ---- side by side with the original GTEx-based confirmatory table -------
old <- tryCatch(read.csv(file.path(OUT, "phewas_neale_confirmatory.csv"),
                         stringsAsFactors = FALSE), error = function(e) NULL)
if (!is.null(old)) {
  cat("\n=== original GTEx confirmatory results, for comparison ===\n")
  print(head(old, 30), row.names = FALSE, digits = 3)
}

write.csv(tab, file.path(OUT, "phewas_metabrain_confirmatory.csv"), row.names = FALSE)
cat("\nwritten to", OUT, "\n")