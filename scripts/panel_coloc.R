## H2b (plan addendum A): colocalization for the informative known-drug panel results.
## Blood: eQTLGen (OpenGWAS eqtl-a-*) and IMSGC 2019 (ieu-b-18) over +/-500 kb of the cis lead SNP (GRCh37).
## Brain: MetaBrain Cortex-EUR full regional files (GRCh38) matched to ieu-b-18 by rsID.
## Rule (written before running): PP.H4 > 0.5 coloc-supported; PP.H3 > PP.H4 LD-confounded; else unresolved.
suppressPackageStartupMessages({ library(TwoSampleMR); library(ieugwasr); library(coloc) })
OUT <- "results"; sink(file.path(OUT, "panel_coloc_log.txt"), split = TRUE)
cat("panel colocalization --", format(Sys.time()), "\n\n")
S_MS <- 47429 / 115803; N_MS <- 115803
h2 <- read.csv(file.path(OUT, "followup_h2_panel.csv"), stringsAsFactors = FALSE)
inf <- h2[h2$informative & !is.na(h2$expected), ]
ens <- c(TYK2="ENSG00000105397", TNFRSF1A="ENSG00000067182", IFNAR1="ENSG00000142166", IFNAR2="ENSG00000159110",
         ITGA4="ENSG00000115232", IL2RA="ENSG00000134460", S1PR1="ENSG00000170989")
chrom <- c(TYK2=19, TNFRSF1A=12, IFNAR1=21, IFNAR2=21, ITGA4=2, IL2RA=10, S1PR1=1)

retry <- function(expr) { for (k in 1:4) { r <- tryCatch(expr(), error = function(e) e); if (!inherits(r, "error")) return(r)
  message("retry ", k, ": ", substr(conditionMessage(r), 1, 100)); Sys.sleep(30) }; NULL }
classify <- function(h3, h4) if (h4 > 0.5) "coloc-supported" else if (h3 > h4) "LD-confounded" else "unresolved"
run_coloc <- function(d, eqtl_n, label) {
  d <- d[is.finite(d$se_e) & d$se_e > 0 & is.finite(d$se_m) & d$se_m > 0 & is.finite(d$maf) & d$maf > 0 & d$maf < 0.5, ]
  d <- d[!duplicated(d$snp), ]
  if (nrow(d) < 20) { cat(label, ": too few variants (", nrow(d), ")\n"); return(NULL) }
  r <- suppressWarnings(suppressMessages(coloc.abf(
    list(beta = d$b_e, varbeta = d$se_e^2, N = eqtl_n, MAF = d$maf, type = "quant", snp = d$snp),
    list(beta = d$b_m, varbeta = d$se_m^2, N = N_MS, s = S_MS, MAF = d$maf, type = "cc", snp = d$snp))))
  s <- r$summary; top <- r$results[which.max(r$results$SNP.PP.H4), ]
  data.frame(nsnps = nrow(d), lead_eqtl_p = min(d$p_e), lead_ms_p = min(d$p_m),
             PP.H3 = s[["PP.H3.abf"]], PP.H4 = s[["PP.H4.abf"]], top_snp = top$snp, top_snp_pp = top$SNP.PP.H4,
             class = classify(s[["PP.H3.abf"]], s[["PP.H4.abf"]]))
}
rows <- list()
## ---------------- blood ----------------
for (g in inf$gene[inf$tissue == "blood (eQTLGen)"]) {
  id <- paste0("eqtl-a-", ens[[g]])
  x <- retry(function() extract_instruments(outcomes = id))
  x <- x[as.character(x$chr.exposure) == as.character(chrom[[g]]), ]
  lead <- x[which.min(x$pval.exposure), ]
  reg <- sprintf("%s:%d-%d", lead$chr.exposure, max(1, lead$pos.exposure - 5e5), lead$pos.exposure + 5e5)
  e <- retry(function() associations(variants = reg, id = id, proxies = 0))
  m <- retry(function() associations(variants = reg, id = "ieu-b-18", proxies = 0))
  cat(sprintf("%-9s blood %s: eQTLGen rows %d (max p %.2g) | MS rows %d\n", g, reg, nrow(e), max(e$p), nrow(m)))
  d <- merge(e[, c("rsid","ea","nea","eaf","beta","se","p","n")], m[, c("rsid","ea","nea","beta","se","p")], by = "rsid", suffixes = c("_e","_m"))
  d <- d[(d$ea_e == d$ea_m & d$nea_e == d$nea_m) | (d$ea_e == d$nea_m & d$nea_e == d$ea_m), ]
  d <- data.frame(snp = d$rsid, b_e = d$beta_e, se_e = d$se_e, p_e = d$p_e, b_m = d$beta_m, se_m = d$se_m, p_m = d$p_m,
                  maf = pmin(d$eaf, 1 - d$eaf))
  r <- run_coloc(d, round(median(e$n, na.rm = TRUE)), paste(g, "blood"))
  if (!is.null(r)) rows[[length(rows) + 1]] <- cbind(gene = g, tissue = "blood (eQTLGen)", eqtl_rows_max_p = max(e$p), r)
}
## ---------------- brain (MetaBrain cortex regional files) ----------------
ms_cache <- "data/ms_gwas_metabrain_regions.csv"
ms <- if (file.exists(ms_cache)) read.csv(ms_cache, stringsAsFactors = FALSE) else NULL
for (g in inf$gene[inf$tissue == "brain cortex (MetaBrain)"]) {
  f <- file.path("data/metabrain/regions", paste0(tolower(g), "_cortex-EUR.tsv"))
  if (!file.exists(f)) { cat(g, "brain: region file", f, "not present yet - skipped\n"); next }
  b <- read.delim(f, stringsAsFactors = FALSE)
  b$rsid <- vapply(strsplit(b$SNP, ":"), `[`, "", 3)
  b <- b[grepl("^rs", b$rsid) & b$MetaPN >= 0.5 * max(b$MetaPN), ]
  todo <- setdiff(b$rsid, ms$rsid)
  if (length(todo)) {
    got <- lapply(split(todo, ceiling(seq_along(todo) / 500)), function(ch)
      retry(function() as.data.frame(associations(ch, id = "ieu-b-18", proxies = 0))[, c("rsid","ea","nea","beta","se","p")]))
    ms <- rbind(ms, do.call(rbind, got)); ms <- ms[!duplicated(ms$rsid), ]; write.csv(ms, ms_cache, row.names = FALSE)
  }
  al <- strsplit(b$SNPAlleles, "/"); b$a1 <- vapply(al, `[`, "", 1); b$a2 <- vapply(al, `[`, "", 2)
  d <- merge(b, ms, by = "rsid")
  d <- d[(d$ea == d$a1 & d$nea == d$a2) | (d$ea == d$a2 & d$nea == d$a1), ]
  cat(sprintf("%-9s brain: MetaBrain variants %d | matched to MS %d\n", g, nrow(b), nrow(d)))
  d <- data.frame(snp = d$rsid, b_e = d$MetaBeta, se_e = d$MetaSE, p_e = d$MetaP, b_m = d$beta, se_m = d$se, p_m = d$p,
                  maf = pmin(d$SNPEffectAlleleFreq, 1 - d$SNPEffectAlleleFreq))
  r <- run_coloc(d, round(median(b$MetaPN)), paste(g, "brain"))
  if (!is.null(r)) rows[[length(rows) + 1]] <- cbind(gene = g, tissue = "brain cortex (MetaBrain)", eqtl_rows_max_p = NA, r)
}
res <- do.call(rbind, rows)
res <- merge(res, inf[, c("gene","tissue","b","p","expected","concordant")], by = c("gene","tissue"))
write.csv(res, file.path(OUT, "panel_coloc.csv"), row.names = FALSE)
cat("\n"); print(format(res, digits = 3), row.names = FALSE)
cs <- res[res$class == "coloc-supported", ]
cat(sprintf("\nconcordance, all informative tested here: %d/%d | coloc-supported only: %d/%d\n",
            sum(res$concordant), nrow(res), sum(cs$concordant), nrow(cs)))
sink()
