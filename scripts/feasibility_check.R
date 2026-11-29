## Feasibility check for the proposed follow-up analyses (pre-registration stage).
## EXPOSURE SIDE ONLY: this script never queries an MS association, so it does
## not reveal any result the pre-registration is meant to predict.
##   1. MetaBrain and eQTLGen instruments for JAK1 and a panel of genes whose
##      drugs have a known effect in MS (the "known-drug panel")
##   2. which MS outcome datasets exist on OpenGWAS, and their sizes
##   3. whether OpenGWAS holds any protein (pQTL) dataset for JAK1/2/3 or TYK2
suppressPackageStartupMessages({ library(ieugwasr); library(httr); library(jsonlite) })
OUT <- "results"; dir.create(OUT, showWarnings = FALSE)
sink(file.path(OUT, "feasibility_check.txt"), split = TRUE)
cat("feasibility check --", format(Sys.time()), "\n\n")

panel <- data.frame(
  gene = c("JAK1","TYK2","TNFRSF1A","IFNAR1","IFNAR2","S1PR1","ITGA4","IL2RA","CD52","MS4A1"),
  ensg = c("ENSG00000162434","ENSG00000105397","ENSG00000067182","ENSG00000142166",
           "ENSG00000159110","ENSG00000170989","ENSG00000115232","ENSG00000134460",
           "ENSG00000169442","ENSG00000156738"),
  chr  = c(1,19,12,21,21,1,2,10,1,11),
  drug = c("(study gene)","deucravacitinib / P1104A","anti-TNF (worsens MS)","interferon-beta",
           "interferon-beta","fingolimod, siponimod","natalizumab","daclizumab",
           "alemtuzumab","ocrelizumab, rituximab"),
  stringsAsFactors = FALSE)

## ---- 1a. MetaBrain conditionally independent signals ------------------
url <- paste0("https://eqtlgen.molgeniscloud.org/api/v2/metabrain_cis_eqtl_v2",
              "?q=GeneSymbol=in=(", paste(panel$gene, collapse = ","), ")&num=1000")
mb <- tryCatch({ r <- httr::GET(url, httr::timeout(120)); httr::stop_for_status(r)
                 jsonlite::fromJSON(httr::content(r, "text", encoding = "UTF-8"))$items },
               error = function(e) { cat("MetaBrain API failed:", conditionMessage(e), "\n"); NULL })
if (!is.null(mb) && nrow(mb)) {
  mb <- mb[grepl("EUR", mb$Brainregion), ]
  write.csv(mb[, intersect(c("GeneSymbol","Brainregion","QTLRank","SNP","MetaBeta","MetaSE","MetaP","MetaPN"), names(mb))],
            file.path(OUT, "feasibility_metabrain_panel.csv"), row.names = FALSE)
  cat("=== MetaBrain (EUR) conditionally independent cis-eQTL signals per gene x region ===\n")
  print(table(factor(mb$GeneSymbol, levels = panel$gene), mb$Brainregion))
}

## ---- 1b. eQTLGen blood top hits (cis = same chromosome as the gene) ---
cat("\n=== eQTLGen (OpenGWAS) LD-clumped top hits ===\n")
for (i in seq_len(nrow(panel))) {
  id <- paste0("eqtl-a-", panel$ensg[i])
  th <- tryCatch(ieugwasr::tophits(id = id), error = function(e) NULL)
  if (is.null(th) || !nrow(th)) { cat(sprintf("%-9s %s: no top hits / dataset missing\n", panel$gene[i], id)); next }
  cis <- sum(as.character(th$chr) == as.character(panel$chr[i]))
  cat(sprintf("%-9s %-24s top hits %2d | cis %2d | trans %2d | min p %.1e | drug: %s\n",
              panel$gene[i], id, nrow(th), cis, nrow(th) - cis, min(th$p), panel$drug[i]))
}

## ---- 2. MS outcome datasets available -------------------------------
cat("\n=== OpenGWAS datasets with 'multiple sclerosis' in the trait ===\n")
gi <- tryCatch(ieugwasr::gwasinfo(), error = function(e) NULL)
if (!is.null(gi)) {
  ms <- gi[grepl("multiple sclerosis", gi$trait, ignore.case = TRUE), ]
  print(as.data.frame(ms[, intersect(c("id","trait","author","year","ncase","ncontrol","sample_size","population"), names(ms))]), row.names = FALSE)
  ## ---- 3. protein datasets for the JAK family ------------------------
  cat("\n=== OpenGWAS protein datasets mentioning JAK1/JAK2/JAK3/TYK2 ===\n")
  pq <- gi[grepl("^prot-", gi$id) & grepl("JAK1|JAK2|JAK3|TYK2|Janus|Tyrosine-protein kinase JAK|Non-receptor tyrosine-protein kinase TYK2",
                                           gi$trait, ignore.case = TRUE), ]
  if (nrow(pq)) print(as.data.frame(pq[, intersect(c("id","trait","author","year","sample_size"), names(pq))]), row.names = FALSE) else cat("none found\n")
}
sink()
