# data/ (not included in this repository)
The pipeline downloads or reads these inputs; they are not committed because they are large or their licences do not allow redistribution.

| Input | How to get it |
|---|---|
| GTEx v8 brain eQTLs, eQTLGen blood eQTLs, IMSGC 2019 MS GWAS (`ieu-b-18`), UK Biobank MS (`ukb-b-17670`) | Queried automatically from IEU OpenGWAS / GTEx Portal by the notebook and scripts (needs an OpenGWAS token in `~/.Renviron` as `OPENGWAS_JWT=...`) |
| MetaBrain 2021-07-23 release (cortex chr1, chr9, chr10, chr12, chr19; cerebellum chr1) | https://www.metabrain.nl — download, then run `Extract MetaBrain Regions.command`. Redistribution is not permitted. |
| Bryois et al. 2022 brain cell-type eQTLs (chr1, 8 cell types + `snp_pos.txt.gz`) | Zenodo record 6104982 (CC BY 4.0); `Download Extra Data.command` |
| FinnGen R13 `G6_MS` summary statistics | Register at https://www.finngen.fi/access_results; `Get FinnGen MS.command` downloads `finngen_R13_G6_MS.gz` |
