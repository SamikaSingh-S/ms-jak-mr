## Check the rebuilt results against the expected values.
## Run from the project folder (Final copy) after everything else has run.
##
## Note: jak1_ingene_meta.R hardcodes its two inputs, so its pooled estimate
## reproduces whether or not the rebuild did. The checks on the two input
## estimates below are the ones that actually test the rebuild.

ok <- TRUE
chk <- function(label, got, want, tol) {
  if (length(got) == 0 || is.na(got)) {
    cat(sprintf("  MISSING  %-46s expected %s\n", label, format(want)))
    ok <<- FALSE; return(invisible())
  }
  flipped <- sign(got) != sign(want) && want != 0
  close   <- abs(got - want) <= tol
  tag <- if (flipped) "SIGN FLIP" else if (close) "OK" else "DIFFERS"
  if (!close) ok <<- FALSE
  cat(sprintf("  %-8s %-46s got %-14s expected %s\n",
              tag, label, format(signif(got, 6)), format(want)))
}
rd <- function(f) {
  p <- file.path("results", f)
  if (!file.exists(p)) { cat("  MISSING  file results/", f, "\n", sep = ""); ok <<- FALSE; return(NULL) }
  read.csv(p, stringsAsFactors = FALSE)
}

cat("=== 1. headline: results/jak1_ingene_meta.csv ===\n")
m <- rd("jak1_ingene_meta.csv")
if (!is.null(m)) {
  chk("pooled beta", m$beta[1], -0.111007, 5e-7)
  chk("pooled SE",   m$se[1],    0.024328, 5e-7)
  chk("pooled p (3 sig. fig.)", signif(m$pval[1], 3), 5.04e-06, 5e-9)
}

cat("\n=== 2. the inputs it hardcodes, recomputed by the rebuild ===\n")
s <- rd("mr_metabrain_jak1_cortex_singlesnp.csv")
if (!is.null(s)) {
  r <- s[s$SNP == "rs2230588", ]
  chk("rs2230588 cortex Wald ratio b",  r$b[1],  -0.102061, 5e-7)
  chk("rs2230588 cortex Wald ratio SE", r$se[1],  0.028349, 5e-7)
}
cb <- rd("mr_metabrain_jak1_cerebellum.csv")
if (!is.null(cb)) {
  cat(sprintf("  (cerebellum arm used %s instrument(s), method: %s)\n", cb$nsnp[1], cb$method[1]))
  if (cb$nsnp[1] == 1) {
    chk("rs1390956 cerebellum Wald ratio b",  cb$b[1],  -0.136003, 5e-7)
    chk("rs1390956 cerebellum Wald ratio SE", cb$se[1],  0.047385, 5e-7)
  } else {
    cat("  CHECK    cerebellum used more than one SNP, so rs1390956 alone can't be read from this file\n")
    ok <- FALSE
  }
}

cat("\n=== 3. files the notebook should have written ===\n")
f <- list.files("results")
cat("  results/ now holds", length(f), "files\n")

cat("\n", if (ok) "ALL CHECKS PASSED" else "SOME CHECKS FAILED - see above", "\n", sep = "")
