# jak1_celltype.R -- H4 (exploratory, pre-written in ANALYSIS_PLAN_2026-11-28.md Addendum A)
# JAK1 cis-eQTLs in 8 brain cell types (Bryois et al. 2022, Nat Neurosci; Zenodo 6104982, CC BY 4.0)
#   -> per cell type: Wald-ratio MR with the lead JAK1 SNP, and coloc.abf over the full 1 Mb window,
#      against MS risk (IMSGC 2019, OpenGWAS ieu-b-18).
# Bryois files: "<CellType>.1.gz", space separated, no header: gene, rsid, dist_TSS, p, beta.
# Alleles come from snp_pos.txt.gz. Bryois gives no SE: SE = |beta| / |qnorm(p/2)|.
# Bryois gives no allele frequency: MAF is taken from the MetaBrain Cortex-EUR JAK1 region (EUR).
# Sample size per cell type is not in the files; N = 192 individuals (study total) is used for coloc (assumption, logged).
suppressPackageStartupMessages({ library(coloc); library(ieugwasr) })
dir.create("results", showWarnings = FALSE)
GENE <- "JAK1_ENSG00000162434"
CTS <- c("Astrocytes", "Endothelial.cells", "Excitatory.neurons", "Inhibitory.neurons",
         "Microglia", "Oligodendrocytes", "OPCs...COPs", "Pericytes")
N_EQTL <- 192
S_MS <- 47429 / 115803; N_MS <- 115803
KEY_SNPS <- c("rs2230588", "rs1390956")   # the two pre-specified in-gene MetaBrain instruments
logf <- file("results/jak1_celltype_log.txt", "w")
say <- function(...) { s <- sprintf(...); cat(s, "\n"); cat(s, "\n", file = logf) }
retry <- function(f, n = 4) { for (i in seq_len(n)) { r <- tryCatch(f(), error = function(e) e)
  if (!inherits(r, "error")) return(r); message("retry ", i, ": ", conditionMessage(r)); Sys.sleep(5 * i) }; stop(r) }
say("JAK1 brain cell-type analysis (H4, exploratory) -- %s", format(Sys.time()))

## 1. eQTL rows for JAK1 per cell type --------------------------------------
eq <- list()
for (ct in CTS) {
  f <- sprintf("data/bryois/%s.1.gz", ct)
  if (!file.exists(f)) { say("%-20s file missing - skipped", ct); next }
  if (system2("gzip", c("-t", shQuote(f)), stdout = FALSE, stderr = FALSE) != 0) { say("%-20s file incomplete/corrupt - skipped", ct); next }
  x <- tryCatch(read.table(pipe(sprintf("gzip -dc '%s' | grep -F '%s '", f, GENE)),
                           col.names = c("gene", "rsid", "dist", "p", "beta"), stringsAsFactors = FALSE),
                error = function(e) NULL)
  if (is.null(x) || !nrow(x)) { say("%-20s JAK1 not tested in this cell type (no rows)", ct); next }
  x$celltype <- ct; eq[[ct]] <- x
  say("%-20s JAK1 rows %5d | lead %s p %.3g beta %.3f", ct, nrow(x), x$rsid[which.min(x$p)], min(x$p), x$beta[which.min(x$p)])
}
if (!length(eq)) stop("no cell-type JAK1 data found")
eq <- do.call(rbind, eq)

## 2. alleles (snp_pos.txt.gz) ------------------------------------------------
tmp <- tempfile(); writeLines(unique(eq$rsid), tmp)
hdr <- strsplit(readLines(pipe("gzip -dc data/bryois/snp_pos.txt.gz | head -1")), "[ \t]+")[[1]]
say("snp_pos header: %s", paste(hdr, collapse = " | "))
## awk hash lookup (macOS grep -wFf with thousands of patterns is extremely slow)
pos <- read.table(pipe(sprintf("gzip -dc data/bryois/snp_pos.txt.gz | awk 'NR==FNR {k[$1]; next} ($1 in k)' '%s' -", tmp)),
                  col.names = hdr, stringsAsFactors = FALSE, header = FALSE)
rs_col <- names(pos)[vapply(pos, function(v) mean(grepl("^rs[0-9]+$", v)) > 0.9, logical(1))][1]
ea_col <- grep("effect", names(pos), ignore.case = TRUE, value = TRUE)[1]
oa_col <- grep("other|non|ref|alt", setdiff(names(pos), ea_col), ignore.case = TRUE, value = TRUE)[1]
say("allele columns used: rsid=%s effect=%s other=%s (beta is per effect allele)", rs_col, ea_col, oa_col)
if (any(is.na(c(rs_col, ea_col, oa_col)))) stop("could not identify allele columns in snp_pos header - check log")
pos <- unique(data.frame(rsid = pos[[rs_col]], ea_e = toupper(pos[[ea_col]]), nea_e = toupper(pos[[oa_col]])))
pos <- pos[!duplicated(pos$rsid), ]
eq <- merge(eq, pos, by = "rsid")

## 3. MAF from MetaBrain Cortex-EUR JAK1 region --------------------------------
mb <- read.delim("data/metabrain/regions/jak1_cortex-EUR.tsv", stringsAsFactors = FALSE)
mb$rsid <- vapply(strsplit(mb$SNP, ":"), `[`, "", 3)
mb <- mb[!duplicated(mb$rsid), c("rsid", "SNPEffectAllele", "SNPEffectAlleleFreq", "MetaBeta", "MetaP")]
eq <- merge(eq, data.frame(rsid = mb$rsid, maf = pmin(mb$SNPEffectAlleleFreq, 1 - mb$SNPEffectAlleleFreq)), by = "rsid")

## 4. MS GWAS (cache + OpenGWAS for missing rsIDs) ------------------------------
cache <- "data/ms_gwas_metabrain_regions.csv"
ms <- read.csv(cache, stringsAsFactors = FALSE)[, c("rsid", "ea", "nea", "beta", "se", "p")]
todo <- setdiff(unique(eq$rsid), ms$rsid)
if (length(todo)) {
  say("querying ieu-b-18 for %d rsIDs not in the cache", length(todo))
  got <- lapply(split(todo, ceiling(seq_along(todo) / 500)), function(ch)
    retry(function() as.data.frame(associations(ch, id = "ieu-b-18", proxies = 0))))
  got <- do.call(rbind, lapply(got, function(g) if (nrow(g)) g[, c("rsid", "ea", "nea", "beta", "se", "p")] else NULL))
  if (!is.null(got)) ms <- rbind(ms, got)
}
ms <- ms[!duplicated(ms$rsid), ]
names(ms) <- c("rsid", "ea_m", "nea_m", "b_m", "se_m", "p_m")
d0 <- merge(eq, ms, by = "rsid")
same <- d0$ea_e == d0$ea_m & d0$nea_e == d0$nea_m
flip <- d0$ea_e == d0$nea_m & d0$nea_e == d0$ea_m
d0 <- d0[same | flip, ]; d0$b_m <- ifelse((d0$ea_e == d0$ea_m & d0$nea_e == d0$nea_m), d0$b_m, -d0$b_m)
pal <- paste0(d0$ea_e, d0$nea_e) %in% c("AT", "TA", "CG", "GC")
d0 <- d0[!(pal & d0$maf > 0.42), ]
z <- abs(qnorm(d0$p / 2)); d0$se_e <- abs(d0$beta) / z
d0 <- d0[is.finite(d0$se_e) & d0$se_e > 0 & d0$maf > 0, ]

## 5. per cell type: MR (lead SNP) + coloc ---------------------------------------
out <- list(); key <- list()
for (ct in unique(d0$celltype)) {
  d <- d0[d0$celltype == ct, ]
  l <- d[which.min(d$p), ]
  F <- (l$beta / l$se_e)^2
  wald <- l$b_m / l$beta; wse <- l$se_m / abs(l$beta); wp <- 2 * pnorm(-abs(wald / wse))
  cc <- suppressWarnings(coloc.abf(
    list(beta = d$beta, varbeta = d$se_e^2, type = "quant", N = N_EQTL, MAF = d$maf, snp = d$rsid),
    list(beta = d$b_m, varbeta = d$se_m^2, type = "cc", s = S_MS, N = N_MS, snp = d$rsid)))
  pp <- cc$summary
  top <- cc$results[which.max(cc$results$SNP.PP.H4), ]
  cls <- if (pp["PP.H4.abf"] > 0.8) "strong coloc" else if (pp["PP.H4.abf"] > 0.5) "moderate coloc" else
         if (pp["PP.H3.abf"] > pp["PP.H4.abf"]) "LD-confounded (H3>H4)" else "unresolved"
  out[[ct]] <- data.frame(celltype = ct, nsnps = nrow(d), lead_snp = l$rsid, lead_eqtl_p = l$p, lead_eqtl_beta = l$beta,
    F_stat = F, lead_ms_p = l$p_m, wald_beta = wald, wald_se = wse, wald_p = wp,
    OR = exp(wald), OR_lo = exp(wald - 1.96 * wse), OR_hi = exp(wald + 1.96 * wse),
    min_ms_p_window = min(d$p_m), PP.H0 = pp["PP.H0.abf"], PP.H1 = pp["PP.H1.abf"], PP.H2 = pp["PP.H2.abf"],
    PP.H3 = pp["PP.H3.abf"], PP.H4 = pp["PP.H4.abf"], top_h4_snp = top$snp, top_h4_snp_pp = top$SNP.PP.H4,
    class = cls, weak_instrument = F < 10, row.names = NULL)
  for (s in KEY_SNPS) { k <- d[d$rsid == s, ]
    if (nrow(k)) { m <- mb[mb$rsid == s, ]
      b_mbdir <- if (nrow(m) && k$ea_e == toupper(m$SNPEffectAllele)) k$beta else -k$beta
      key[[paste(ct, s)]] <- data.frame(celltype = ct, snp = s, bryois_beta_per_metabrain_effect_allele = b_mbdir,
        bryois_p = k$p, metabrain_cortex_beta = if (nrow(m)) m$MetaBeta else NA,
        same_direction = if (nrow(m)) sign(b_mbdir) == sign(m$MetaBeta) else NA) } }
}
res <- do.call(rbind, out)
write.csv(res, "results/jak1_celltype.csv", row.names = FALSE)
if (length(key)) { key <- do.call(rbind, key); write.csv(key, "results/jak1_celltype_key_snps.csv", row.names = FALSE) }

say("\nPer cell type (Wald ratio = per eQTL-effect-allele-scaled unit of JAK1 expression; Bonferroni alpha for 8 cell types = %.4f):", 0.05 / 8)
op <- options(width = 200)
print(res[, c("celltype", "nsnps", "lead_snp", "lead_eqtl_p", "F_stat", "lead_ms_p", "wald_beta", "wald_p", "OR", "OR_lo", "OR_hi", "PP.H3", "PP.H4", "top_h4_snp", "class")], digits = 3, row.names = FALSE)
capture.output(print(res, digits = 3, row.names = FALSE), file = logf, append = FALSE)
if (length(key)) { say("\nPre-specified in-gene instruments in each cell type (direction vs MetaBrain cortex):"); print(key, digits = 3, row.names = FALSE)
  capture.output(print(key, digits = 3, row.names = FALSE), file = logf) }
say("\nDeviations / assumptions: SE derived from p and beta; N = %d for every cell type; MAF from MetaBrain Cortex-EUR; only SNPs present in Bryois, MetaBrain JAK1 region and IMSGC are used.", N_EQTL)
close(logf); options(op)
