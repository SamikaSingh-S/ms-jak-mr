## Colocalisation of MetaBrain brain cis-eQTLs with the MS GWAS, using FULL
## regional summary statistics.
##
## Why this is needed. The GTEx colocalisation in the notebook (Table 3) could
## only use the significant GTEx variants returned by the API. Leaving out the
## null variants in a region biases PP.H4 upward, and GTEx brain samples are small
## (n = 175-209). The MetaBrain files in data/metabrain/regions/ hold every
## tested variant within 1 Mb of each gene (n up to ~2,700 for cortex), with
## allele frequencies, so a standard colocalisation is possible.
##
## Inputs
##   data/metabrain/regions/{jak1_cortex,jak1_cerebellum,jak2_cortex,jak3_cortex}-EUR.tsv
##       (made by extract_metabrain_regions.sh from the MetaBrain 2021-07-23 release, GRCh38)
##   MS GWAS ieu-b-18 (IMSGC 2019, GRCh37) fetched from OpenGWAS by rsID and cached in
##       data/ms_gwas_metabrain_regions.csv. Matching is by rsID, so the build
##       difference does not matter.
## Output
##   results/metabrain_coloc.csv
##
## Method: coloc::coloc.abf with default priors (p1 = p2 = 1e-4, p12 = 1e-5);
## PP.H4 is also reported at p12 = 5e-6 and 1e-6. Each gene is run over the
## whole 1 Mb window and over a window restricted to the gene body +/- 50 kb.
## The second run matters for JAK1 cortex, where MetaBrain reports several
## conditionally independent eQTL signals, two of them at the LEPR/LEPROT locus
## several hundred kb away; coloc.abf assumes one causal variant per trait.

suppressPackageStartupMessages({ library(ieugwasr); library(coloc) })

OUT   <- "results"; dir.create(OUT, showWarnings = FALSE)
REG   <- "data/metabrain/regions"
CACHE <- "data/ms_gwas_metabrain_regions.csv"
N_CASE <- 47429; N_CTRL <- 68374
N_MS <- N_CASE + N_CTRL; S_MS <- N_CASE / N_MS

## gene bodies, GRCh38 (MetaBrain coordinates)
SETS <- list(
  list(id = "JAK1 cortex",     file = "jak1_cortex-EUR.tsv",     gene = c(64833229, 65067754)),
  list(id = "JAK1 cerebellum", file = "jak1_cerebellum-EUR.tsv", gene = c(64833229, 65067754)),
  list(id = "JAK2 cortex",     file = "jak2_cortex-EUR.tsv",     gene = c(4984390,  5129948)),
  list(id = "JAK3 cortex",     file = "jak3_cortex-EUR.tsv",     gene = c(17824780, 17848071)))

read_mb <- function(f) {
  d <- read.delim(file.path(REG, f), stringsAsFactors = FALSE)
  d$rsid <- vapply(strsplit(d$SNP, ":"), `[`, "", 3)
  al <- strsplit(d$SNPAlleles, "/")
  d$a1 <- vapply(al, `[`, "", 1); d$a2 <- vapply(al, `[`, "", 2)
  d$maf <- pmin(d$SNPEffectAlleleFreq, 1 - d$SNPEffectAlleleFreq)
  ## keep rsIDs with a usable SE and frequency, tested in at least half the samples
  d <- d[grepl("^rs", d$rsid) & is.finite(d$MetaSE) & d$MetaSE > 0 &
         is.finite(d$maf) & d$maf > 0 & d$MetaPN >= 0.5 * max(d$MetaPN), ]
  d[!duplicated(d$rsid), ]
}
mb <- lapply(SETS, function(s) read_mb(s$file)); names(mb) <- vapply(SETS, `[[`, "", "id")
for (k in names(mb)) cat(sprintf("%-16s %5d MetaBrain variants (n up to %d)\n", k, nrow(mb[[k]]), max(mb[[k]]$MetaPN)))

## ---- MS GWAS for every rsID, cached ------------------------------------
all_rs <- unique(unlist(lapply(mb, `[[`, "rsid")))
ms <- if (file.exists(CACHE)) read.csv(CACHE, stringsAsFactors = FALSE) else NULL
todo <- setdiff(all_rs, ms$rsid)
if (length(todo)) {
  cat("fetching", length(todo), "rsIDs from ieu-b-18 ...\n")
  chunks <- split(todo, ceiling(seq_along(todo) / 500))
  got <- list()
  for (i in seq_along(chunks)) {
    for (attempt in 1:4) {
      r <- tryCatch(ieugwasr::associations(chunks[[i]], id = "ieu-b-18", proxies = 0),
                    error = function(e) e)
      if (!inherits(r, "error")) break
      msg <- conditionMessage(r)
      if (grepl("401", msg)) stop("OpenGWAS 401: token missing or expired (see ~/.Renviron)")
      message("chunk ", i, " attempt ", attempt, " failed: ", substr(msg, 1, 120)); Sys.sleep(60)
    }
    if (inherits(r, "error")) stop("OpenGWAS kept failing on chunk ", i)
    if (nrow(r)) got[[length(got) + 1]] <- as.data.frame(r)[, c("rsid", "ea", "nea", "beta", "se", "p")]
    cat(sprintf("  chunk %d/%d: %d rows\n", i, length(chunks), if (nrow(r)) nrow(r) else 0))
  }
  ms <- rbind(ms, do.call(rbind, got))
  ms <- ms[!duplicated(ms$rsid), ]
  write.csv(ms, CACHE, row.names = FALSE)
}
cat("MS GWAS rows available:", nrow(ms), "of", length(all_rs), "rsIDs\n\n")

## ---- colocalisation ----------------------------------------------------
pp <- function(d, p12) {
  d1 <- list(beta = d$MetaBeta, varbeta = d$MetaSE^2, N = round(median(d$MetaPN)),
             MAF = d$maf, type = "quant", snp = d$rsid)
  d2 <- list(beta = d$beta, varbeta = d$se^2, N = N_MS, s = S_MS,
             MAF = d$maf, type = "cc", snp = d$rsid)
  suppressWarnings(suppressMessages(coloc.abf(d1, d2, p12 = p12)))
}
rows <- list()
for (s in SETS) {
  d <- merge(mb[[s$id]], ms, by = "rsid")
  ## same two alleles in both datasets (either orientation); sign is irrelevant to coloc.abf
  ok <- (d$ea == d$a1 & d$nea == d$a2) | (d$ea == d$a2 & d$nea == d$a1)
  d <- d[ok & is.finite(d$se) & d$se > 0, ]
  for (w in c("1 Mb window", "gene body +/- 50 kb")) {
    dd <- if (w == "1 Mb window") d else
      d[d$SNPPos >= s$gene[1] - 50000 & d$SNPPos <= s$gene[2] + 50000, ]
    if (nrow(dd) < 20) { cat(s$id, w, ": too few variants\n"); next }
    r  <- pp(dd, 1e-5)
    sm <- r$summary
    top <- r$results[which.max(r$results$SNP.PP.H4), ]
    rows[[length(rows) + 1]] <- data.frame(
      gene_tissue = s$id, window = w, nsnps = nrow(dd),
      eqtl_n = round(median(dd$MetaPN)),
      lead_eqtl = dd$rsid[which.min(dd$MetaP)], lead_eqtl_p = min(dd$MetaP),
      lead_ms = dd$rsid[which.min(dd$p)], lead_ms_p = min(dd$p),
      PP.H0 = sm[["PP.H0.abf"]], PP.H1 = sm[["PP.H1.abf"]], PP.H2 = sm[["PP.H2.abf"]],
      PP.H3 = sm[["PP.H3.abf"]], PP.H4 = sm[["PP.H4.abf"]],
      PP.H4_p12_5e6 = pp(dd, 5e-6)$summary[["PP.H4.abf"]],
      PP.H4_p12_1e6 = pp(dd, 1e-6)$summary[["PP.H4.abf"]],
      top_coloc_snp = top$snp, top_coloc_snp_pp = top$SNP.PP.H4)
  }
}
res <- do.call(rbind, rows)
write.csv(res, file.path(OUT, "metabrain_coloc.csv"), row.names = FALSE)
print(format(res, digits = 3), row.names = FALSE)
cat("\nwrote", file.path(OUT, "metabrain_coloc.csv"), "\n")
