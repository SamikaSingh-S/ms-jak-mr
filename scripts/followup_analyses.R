## Follow-up analyses, run as written in claude/preregistration-draft-2026-11-28.md
## (planned 28 Nov 2026; NOT formally registered before running - stated in the paper).
##   H1  replication of JAK1 -> MS in data independent of IMSGC 2019
##   H2  known-drug calibration panel (IMSGC 2019 outcome)
##   H3  TYK2 protein-level MR (exploratory)
## Deviations / clarifications are printed as "DEVIATION:" lines and collected in
## results/followup_deviations.txt.
suppressPackageStartupMessages({ library(TwoSampleMR); library(ieugwasr); library(httr); library(jsonlite) })
OUT <- "results"; dir.create(OUT, showWarnings = FALSE)
sink(file.path(OUT, "followup_log.txt"), split = TRUE)
cat("follow-up analyses --", format(Sys.time()), "\n\n")
DEV <- character(0); dev <- function(x) { DEV <<- c(DEV, x); cat("DEVIATION:", x, "\n") }

aligned_eaf <- function(rsid, ea) {
  af <- tryCatch(ieugwasr::afl2_rsid(unique(rsid)), error = function(e) NULL)
  if (is.null(af) || !nrow(af)) return(rep(NA_real_, length(rsid)))
  i <- match(rsid, af$rsid)
  ## Corrected 28 Nov 2026: as used here, afl2_rsid's AF.EUR matched the frequency of the allele labelled `ref`
  ## (checked against MetaBrain's own frequencies and FinnGen R13 at rs2230588 and rs1390956), so the earlier
  ## mapping returned 1 - EAF. No result changed: the two palindromic panel instruments were already dropped as
  ## intermediate-frequency, and Steiger uses 2f(1-f), which is symmetric.
  ifelse(toupper(af$ref[i]) == toupper(ea), af$AF.EUR[i],
         ifelse(toupper(af$alt[i]) == toupper(ea), 1 - af$AF.EUR[i], NA_real_))
}
mb_exposure <- function(d, label) {
  d$rsid <- vapply(strsplit(d$SNP, ":"), `[`, "", 3)
  al <- strsplit(d$SNPAlleles, "/")
  a1 <- vapply(al, `[`, "", 1); a2 <- vapply(al, `[`, "", 2)
  oa <- ifelse(d$SNPEffectAllele == a1, a2, a1)
  data.frame(SNP = d$rsid, beta.exposure = d$MetaBeta, se.exposure = d$MetaSE,
             effect_allele.exposure = d$SNPEffectAllele, other_allele.exposure = oa,
             eaf.exposure = aligned_eaf(d$rsid, d$SNPEffectAllele), pval.exposure = d$MetaP,
             samplesize.exposure = d$MetaPN, exposure = label,
             id.exposure = gsub("[^A-Za-z0-9]+", "_", tolower(label)),
             mr_keep.exposure = TRUE, stringsAsFactors = FALSE)
}
run_mr <- function(exp_dat, outcome_dat) {
  dat <- harmonise_data(exp_dat, outcome_dat, action = 2)
  dat <- dat[dat$mr_keep, ]
  if (!nrow(dat)) return(NULL)
  m <- if (nrow(dat) == 1) "mr_wald_ratio" else if (nrow(dat) < 3) "mr_ivw" else
       c("mr_ivw", "mr_weighted_median", "mr_egger_regression")
  res <- mr(dat, method_list = m)
  st <- tryCatch({ d2 <- dat; if (all(is.na(d2$eaf.outcome))) d2$eaf.outcome <- d2$eaf.exposure
                   s <- steiger_filtering(d2); paste0(sum(s$steiger_dir), "/", nrow(s)) },
                 error = function(e) NA_character_)
  list(dat = dat, res = res, steiger = st)
}
fe <- function(b, se) { w <- 1 / se^2; bb <- sum(w * b) / sum(w); s <- sqrt(1 / sum(w))
  c(b = bb, se = s, p = 2 * pnorm(-abs(bb / s)), Q = sum(w * (b - bb)^2),
    Q_p = if (length(b) > 1) pchisq(sum(w * (b - bb)^2), length(b) - 1, lower.tail = FALSE) else NA) }

## =========================== H1: replication ============================
cat("=========== H1: JAK1 replication in data independent of IMSGC 2019 ===========\n")
raw <- read.csv("data/metabrain_jak_tyk2_raw.csv", stringsAsFactors = FALSE)
raw$rsid <- vapply(strsplit(raw$SNP, ":"), `[`, "", 3)
h1x <- rbind(mb_exposure(raw[raw$rsid == "rs2230588" & raw$Brainregion == "Cortex-EUR", ], "JAK1 in-gene (MetaBrain)"),
             mb_exposure(raw[raw$rsid == "rs1390956" & raw$Brainregion == "Cerebellum-EUR", ], "JAK1 in-gene (MetaBrain)"))
print(h1x[, c("SNP","effect_allele.exposure","other_allele.exposure","eaf.exposure","beta.exposure","se.exposure")], row.names = FALSE)

outcomes <- list()
for (id in c("ukb-b-17670", "finn-b-G6_MS")) {
  o <- tryCatch(extract_outcome_data(snps = h1x$SNP, outcomes = id, proxies = TRUE, rsq = 0.8),
                error = function(e) { cat(id, "failed:", conditionMessage(e), "\n"); NULL })
  if (is.null(o) || !nrow(o)) next
  if (grepl("^ukb-b-", id)) {
    ## ukb-b binary traits were fitted with BOLT-LMM (linear model on 0/1), so beta is on the
    ## risk-difference scale. Convert to log-odds: logOR ~ beta / (mu (1 - mu)), mu = case fraction.
    mu <- 1679 / 462933
    o$beta.outcome <- o$beta.outcome / (mu * (1 - mu)); o$se.outcome <- o$se.outcome / (mu * (1 - mu))
    dev("ukb-b-17670 betas converted from the BOLT-LMM linear scale to log-odds with mu = 1679/462933 (not written in the plan; required for a log-OR analysis).")
  }
  outcomes[[id]] <- o
}
## FinnGen DF13, if the author has downloaded it (finngen_R13_G6_MS.gz in data/)
fg <- list.files("data", pattern = "^finngen_R1[23]_G6_MS.*\\.gz$", full.names = TRUE)
if (length(fg)) {
  ## read only the instrument rows (the full file is ~1 GB); rsids can hold several IDs separated by commas
  pat <- paste(c("^#chrom", unique(h1x$SNP)), collapse = "|")
  f <- read.delim(pipe(sprintf("gzip -dc '%s' | grep -wE '%s'", fg[1], pat)), stringsAsFactors = FALSE, comment.char = "")
  names(f)[1] <- sub("^X\\.", "", names(f)[1])
  f$rsids <- vapply(strsplit(f$rsids, ","), function(v) { h <- v[v %in% h1x$SNP]; if (length(h)) h[1] else NA_character_ }, "")
  f <- f[!is.na(f$rsids), ]
  cat("FinnGen file used:", basename(fg[1]), "| instrument rows found:", nrow(f), "\n")
  dev(paste0("H1 re-run with ", basename(fg[1]), " replacing FinnGen R5. Before this run, the H1 'not supported' rule was corrected to the plan's intent (CI lower bound > OR 0.95); the old code tested the upper bound. The earlier SUPPORTED verdict did not depend on this branch."))
  if (nrow(f)) outcomes[["finngen_DF13"]] <- data.frame(SNP = f$rsids, beta.outcome = f$beta, se.outcome = f$sebeta,
      effect_allele.outcome = f$alt, other_allele.outcome = f$ref, eaf.outcome = f$af_alt, pval.outcome = f$pval,
      outcome = "MS (FinnGen DF13)", id.outcome = "finngen_DF13", mr_keep.outcome = TRUE, stringsAsFactors = FALSE)
} else dev("FinnGen DF13 not yet downloaded; H1 run now with FinnGen R5 (finn-b-G6_MS, 1,048 cases) + UKB. Underpowered; to be re-run with DF13 replacing R5.")

h1rows <- list()
for (id in names(outcomes)) {
  r <- run_mr(h1x, outcomes[[id]]); if (is.null(r)) { cat(id, ": nothing harmonised\n"); next }
  cat("\n--", id, "| instruments:", paste(r$dat$SNP, collapse = ", "), "| Steiger", r$steiger, "\n")
  print(r$res[, c("method","nsnp","b","se","pval")], row.names = FALSE)
  rr <- r$res[1, ]
  h1rows[[id]] <- data.frame(outcome = id, nsnp = rr$nsnp, b = rr$b, se = rr$se, p = rr$pval)
}
h1 <- do.call(rbind, h1rows)
if (!is.null(h1) && nrow(h1)) {
  use <- if ("finngen_DF13" %in% h1$outcome) h1[h1$outcome != "finn-b-G6_MS", ] else h1
  m <- fe(use$b, use$se)
  h1 <- rbind(h1, data.frame(outcome = paste("META:", paste(use$outcome, collapse = " + ")), nsnp = NA,
                             b = m["b"], se = m["se"], p = m["p"]))
  imsgc <- c(b = -0.111007, se = 0.0243277)
  het <- fe(c(m["b"], imsgc["b"]), c(m["se"], imsgc["se"]))
  h1$OR <- exp(h1$b); h1$lo <- exp(h1$b - 1.96 * h1$se); h1$hi <- exp(h1$b + 1.96 * h1$se)
  write.csv(h1, file.path(OUT, "followup_h1_replication.csv"), row.names = FALSE)
  cat("\nH1 summary (OR per SD higher JAK1 expression):\n"); print(h1, row.names = FALSE, digits = 3)
  cat(sprintf("\nheterogeneity vs IMSGC estimate (OR %.3f): Q p = %.3f\n", exp(imsgc["b"]), het["Q_p"]))
  ## plan: a null is "inconclusive" unless the CI rules out a protective effect of OR 0.95 or stronger
  ## (fixed 28 Nov 2026 before the DF13 run: the old test used the upper bound and could never fire for a null)
  verdict <- if (m["b"] < 0 && m["p"] < 0.05) "SUPPORTED" else if (m["b"] >= 0 && m["p"] < 0.05) "NOT SUPPORTED (opposite direction)" else
             if (exp(m["b"] - 1.96 * m["se"]) > 0.95) "NOT SUPPORTED (CI excludes OR <= 0.95)" else "INCONCLUSIVE (underpowered null)"
  cat("H1 verdict by the pre-written rule:", verdict, "\n")
}

## ===================== H2: known-drug calibration panel ===================
cat("\n\n=========== H2: known-drug calibration panel (outcome ieu-b-18) ===========\n")
panel <- data.frame(
  gene = c("TYK2","TNFRSF1A","IFNAR1","IFNAR2","ITGA4","IL2RA","S1PR1","CD52","MS4A1"),
  ensg = c("ENSG00000105397","ENSG00000067182","ENSG00000142166","ENSG00000159110","ENSG00000115232",
           "ENSG00000134460","ENSG00000170989","ENSG00000169442","ENSG00000156738"),
  chr  = c(19,12,21,21,2,10,1,1,11),
  expected = c(1,-1,-1,-1,1,1,1,NA,NA), stringsAsFactors = FALSE)
url <- paste0("https://eqtlgen.molgeniscloud.org/api/v2/metabrain_cis_eqtl_v2",
              "?q=GeneSymbol=in=(", paste(panel$gene, collapse = ","), ")&num=1000")
mbp <- tryCatch({ r <- GET(url, timeout(120)); stop_for_status(r)
                  fromJSON(content(r, "text", encoding = "UTF-8"))$items }, error = function(e) NULL)
if (!is.null(mbp)) write.csv(mbp, "data/metabrain_panel_raw.csv", row.names = FALSE)
ms_out <- function(snps) extract_outcome_data(snps = snps, outcomes = "ieu-b-18", proxies = TRUE, rsq = 0.8)
rows <- list()
for (i in seq_len(nrow(panel))) {
  g <- panel$gene[i]
  ## eQTLGen blood, cis instruments only
  x <- tryCatch(extract_instruments(outcomes = paste0("eqtl-a-", panel$ensg[i])), error = function(e) NULL)
  if (!is.null(x) && nrow(x)) {
    x <- x[as.character(x$chr.exposure) == as.character(panel$chr[i]), ]
    if (nrow(x)) { o <- tryCatch(ms_out(x$SNP), error = function(e) NULL)
      r <- if (!is.null(o) && nrow(o)) run_mr(x, o) else NULL
      if (!is.null(r)) { rr <- r$res[1, ]
        rows[[length(rows) + 1]] <- data.frame(gene = g, tissue = "blood (eQTLGen)", nsnp = rr$nsnp, method = rr$method,
          b = rr$b, se = rr$se, p = rr$pval, steiger = r$steiger, expected = panel$expected[i]) } }
  }
  ## MetaBrain cortex, conditionally independent signals pruned to r2 < 0.05
  if (!is.null(mbp)) {
    d <- mbp[mbp$GeneSymbol == g & mbp$Brainregion == "Cortex-EUR", ]
    if (nrow(d)) {
      x <- mb_exposure(d, paste(g, "cortex (MetaBrain)"))
      if (nrow(x) > 1) { x <- tryCatch(clump_data(x, clump_r2 = 0.05, clump_kb = 10000), error = function(e) x) }
      o <- tryCatch(ms_out(x$SNP), error = function(e) NULL)
      r <- if (!is.null(o) && nrow(o)) run_mr(x, o) else NULL
      if (!is.null(r)) { rr <- r$res[1, ]
        rows[[length(rows) + 1]] <- data.frame(gene = g, tissue = "brain cortex (MetaBrain)", nsnp = rr$nsnp, method = rr$method,
          b = rr$b, se = rr$se, p = rr$pval, steiger = r$steiger, expected = panel$expected[i]) }
    }
  }
}
dev("MetaBrain panel instruments pruned to r2 < 0.05 before IVW (the plan said 'conditionally independent signals' without a pruning threshold; 0.05 matches the main paper's marginally independent arm).")
h2 <- do.call(rbind, rows)
h2$informative <- h2$p < 0.05
h2$concordant <- ifelse(is.na(h2$expected) | !h2$informative, NA, sign(h2$b) == h2$expected)
write.csv(h2, file.path(OUT, "followup_h2_panel.csv"), row.names = FALSE)
print(format(h2, digits = 3), row.names = FALSE)
prim <- h2[!is.na(h2$expected) & h2$informative, ]
cat(sprintf("\nH2: primary-panel informative results %d; concordant %d; discordant %d\n",
            nrow(prim), sum(prim$concordant), sum(!prim$concordant)))
if (nrow(prim)) cat("H2 verdict by the pre-written rule:",
  if (sum(prim$concordant) < nrow(prim) / 2) "expression-MR direction UNRELIABLE for MS drug targets" else "majority concordant", "\n")

## ========================== H3: TYK2 protein ==============================
cat("\n\n=========== H3: TYK2 protein (pQTL) MR, exploratory ===========\n")
h3 <- list()
for (id in c("prot-a-3127", "prot-c-5260_80_3")) {
  x <- tryCatch(extract_instruments(outcomes = id), error = function(e) NULL)
  if (is.null(x) || !nrow(x)) { cat(id, ": no genome-wide significant instruments\n"); next }
  cis <- x[as.character(x$chr.exposure) == "19", ]
  cat(id, ": instruments", nrow(x), "| cis (chr19)", nrow(cis), "\n")
  if (!nrow(cis)) next
  o <- tryCatch(ms_out(cis$SNP), error = function(e) NULL)
  r <- if (!is.null(o) && nrow(o)) run_mr(cis, o) else NULL
  if (!is.null(r)) { rr <- r$res[1, ]; print(r$res[, c("method","nsnp","b","se","pval")], row.names = FALSE)
    h3[[id]] <- data.frame(id = id, snps = paste(r$dat$SNP, collapse = ";"), nsnp = rr$nsnp, b = rr$b, se = rr$se, p = rr$pval,
                           expected_sign = "+ (higher TYK2 protein -> higher MS risk, from P1104A)") }
}
if (length(h3)) write.csv(do.call(rbind, h3), file.path(OUT, "followup_h3_tyk2_pqtl.csv"), row.names = FALSE)

writeLines(DEV, file.path(OUT, "followup_deviations.txt"))
cat("\nDone.\n"); sink()
