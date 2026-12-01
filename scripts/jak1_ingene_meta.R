## The defensible JAK1 brain headline: two independent in-gene cis signals.
##
## Why this supersedes every earlier pooled estimate.
##
##   * The GTEx pool (6 tissue estimates, 4 SNPs, pairwise |r| 0.86-0.997) is
##     not a meta-analysis of independent evidence and is withdrawn.
##   * The MetaBrain "r2 < 0.05 pruned" set of three is marginally independent,
##     but instrument_validity.R shows two of the three (rs1937461, rs10493377)
##     are far stronger eQTLs for LEPR/LEPROT than for JAK1, so they are
##     independent without being valid.
##   * What survives both filters is two variants inside the JAK1 gene body,
##     each the conditional lead of its own signal, in two brain regions:
##         rs2230588  MetaBrain Cortex-EUR      n = 2,681
##         rs1390956  MetaBrain Cerebellum-EUR  n =   492
##     r2 between them = 0.045, so fixed-effect pooling is legitimate here in a
##     way it never was for the GTEx tissue estimates.
##
## Note rs2780821 (MetaBrain cerebellum rank 1) is r2 = 1.000 with rs2230588 and
## was dropped at harmonisation for being palindromic, so the cerebellum arm
## contributes its rank-2 signal only - which is what makes it independent.

suppressPackageStartupMessages(library(ieugwasr))

OUT <- "results"

arms <- data.frame(
  snp    = c("rs2230588", "rs1390956"),
  region = c("MetaBrain Cortex-EUR", "MetaBrain Cerebellum-EUR"),
  eqtl_n = c(2681L, 492L),
  b      = c(-0.102061063190293, -0.13600259606323),
  se     = c(0.0283489832328952, 0.0473854887177937),
  stringsAsFactors = FALSE)

## confirm independence rather than assume it
ld <- tryCatch(ieugwasr::ld_matrix(arms$snp, pop = "EUR"), error = function(e) NULL)
r2 <- if (is.null(ld)) NA_real_ else (ld^2)[1, 2]
cat("r2 between", paste(arms$snp, collapse = " and "), ":", signif(r2, 4), "\n\n")

w  <- 1 / arms$se^2
b  <- sum(arms$b * w) / sum(w)
se <- sqrt(1 / sum(w))
z  <- b / se
p  <- 2 * pnorm(-abs(z))

## Cochran's Q across the two instruments
Q  <- sum(w * (arms$b - b)^2)
Qp <- pchisq(Q, df = nrow(arms) - 1, lower.tail = FALSE)

cat("=== JAK1 brain, fixed-effect pool of two independent in-gene signals ===\n")
print(arms, row.names = FALSE, digits = 4)
cat(sprintf("\npooled beta = %.4f  SE = %.4f  z = %.3f  p = %.3g  OR = %.4f\n",
            b, se, z, p, exp(b)))
cat(sprintf("95%% CI on beta: %.4f to %.4f  (OR %.3f to %.3f)\n",
            b - 1.96 * se, b + 1.96 * se, exp(b - 1.96 * se), exp(b + 1.96 * se)))
cat(sprintf("Cochran's Q = %.3f, df = %d, p = %.3f\n", Q, nrow(arms) - 1L, Qp))

## ---- brain vs blood, using this pool ------------------------------------
blood <- read.csv(file.path(OUT, "mr_blood_jak1.csv"), stringsAsFactors = FALSE)[1, ]
d  <- b - blood$b
s  <- sqrt(se^2 + blood$se^2)
zb <- d / s
pb <- 2 * pnorm(-abs(zb))
cat(sprintf("\nblood JAK1: beta = %.4f  SE = %.4f\n", blood$b, blood$se))
cat(sprintf("brain vs blood: z = %.3f  p = %.4f  blood/brain = %.2fx\n",
            zb, pb, abs(blood$b / b)))

out <- data.frame(
  analysis = "JAK1 brain, two independent in-gene MetaBrain signals",
  snps = paste(arms$snp, collapse = "+"), n_snp = nrow(arms), r2_between = r2,
  beta = b, se = se, pval = p, OR = exp(b),
  ci_low = exp(b - 1.96 * se), ci_high = exp(b + 1.96 * se),
  Q = Q, Q_pval = Qp,
  beta_blood = blood$b, se_blood = blood$se,
  z_vs_blood = zb, p_vs_blood = pb, blood_over_brain = abs(blood$b / b),
  stringsAsFactors = FALSE)
write.csv(out, file.path(OUT, "jak1_ingene_meta.csv"), row.names = FALSE)
cat("\nwritten to", file.path(OUT, "jak1_ingene_meta.csv"), "\n")
