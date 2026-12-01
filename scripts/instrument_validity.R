## Instrument-validity checks for the MetaBrain arm.
##
## Three questions the manuscript has to answer about the instruments, all of
## which turn out to change what can be claimed:
##
##   1. Which of the three pruned JAK1 instruments are actually JAK1 eQTLs?
##      The stepwise MetaBrain table guarantees conditional independence at the
##      JAK1 signal, not that each variant acts through JAK1. Two of the three
##      sit at the LEPR/LEPROT promoter ~350-800 kb away.
##   2. What is rs12093269 (the in-gene instrument excluded at r2 = 0.45, and the
##      MS heterogeneity outlier) actually associated with?
##   3. Is the TYK2 cis-eQTL lead rs280497 tagging the P1104A missense allele
##      rs34536443? They are 1,569 bp apart in the TYK2 gene body, so if they
##      were in LD the TYK2 positive control would collapse into a single signal.
##
## Also pulls the outcome-dataset sample sizes needed for Table 5.

suppressPackageStartupMessages(library(ieugwasr))

OUT <- "results"; dir.create(OUT, showWarnings = FALSE)
sink(file.path(OUT, "instrument_validity.txt"), split = TRUE)
cat("instrument validity checks --", format(Sys.time()), "\n\n")

PRUNED_JAK1 <- c("rs2230588", "rs1937461", "rs10493377")

## ---- 1. what each pruned JAK1 instrument is an eQTL for -----------------
ph <- ieugwasr::phewas(variants = c(PRUNED_JAK1, "rs12093269"), pval = 1e-5)
is_img <- grepl("ukb-b|IDP|dMRI|weighted-mean|tract", ph$trait, ignore.case = TRUE) |
  grepl("Mean (FA|MD|MO|L1|L2|L3|ICVF|OD|ISOVF)", ph$trait)

cat("=== 1. molecular (eQTL / pQTL) associations, p < 1e-5 ===\n")
mol <- ph[grepl("^eqtl-|^prot-", ph$id), ]
print(mol[order(mol$rsid, mol$p), c("rsid", "id", "trait", "beta", "se", "p")],
      row.names = FALSE, digits = 3)

cat("\n=== 2. non-imaging associations by variant ===\n")
for (v in c(PRUNED_JAK1, "rs12093269")) {
  x <- ph[ph$rsid == v, ]
  cat("\n--", v, ": total", nrow(x), "| imaging", sum(is_img[ph$rsid == v]), "\n")
  y <- x[!is_img[ph$rsid == v], ]
  print(head(y[order(y$p), c("id", "trait", "beta", "se", "p")], 12),
        row.names = FALSE, digits = 3)
}

## ---- 3. TYK2: is the eQTL lead a proxy for P1104A? ----------------------
cat("\n=== 3. TYK2 locus LD (EUR) ===\n")
ld <- tryCatch(ieugwasr::ld_matrix(c("rs280497", "rs34536443", "rs56273315"),
                                   pop = "EUR", with_alleles = TRUE),
               error = function(e) { message("ld_matrix: ", e$message); NULL })
if (!is.null(ld)) {
  cat("signed r:\n");  print(round(ld, 4))
  cat("\nr2:\n");      print(round(ld^2, 4))
}
af <- tryCatch(ieugwasr::afl2_rsid(c("rs280497", "rs34536443")), error = function(e) NULL)
if (!is.null(af)) {
  cat("\n1000G frequencies:\n")
  print(as.data.frame(af[, c("rsid", "chrom", "pos", "ref", "alt", "AF.EUR")]),
        row.names = FALSE)
}

## ---- 4. outcome dataset sample sizes for Table 5 ------------------------
cat("\n=== 4. outcome datasets ===\n")
g <- ieugwasr::gwasinfo(c("ieu-b-18", "ebi-a-GCST90013534", "finn-b-K11_IBD",
                          "finn-b-E4_DM1", "ieu-b-102", "ukb-d-30210_irnt",
                          "ukb-d-30090_irnt", "ukb-d-30080_irnt", "ukb-a-126"))
keep <- intersect(c("id", "trait", "author", "year", "sample_size", "ncase",
                    "ncontrol", "population"), names(g))
print(as.data.frame(g[, keep]), row.names = FALSE)
write.csv(as.data.frame(g[, keep]), file.path(OUT, "outcome_datasets.csv"),
          row.names = FALSE)

sink()
cat("written to", file.path(OUT, "instrument_validity.txt"), "\n")
