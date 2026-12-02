## Adds the fgsea p-values to data/exampleEnrichment.rda.
##
## 'exampleEnrichment' is a subset of the gene-set enrichment results for the
## TCGA colon adenocarcinoma (COAD) data analyzed in Vitting-Seerup & Sandelin
## (2017, Molecular Cancer Research 15:1206). Enrichment was computed with
## fgsea::fgseaMultilevel(scoreType = "pos", minSize = 10, maxSize = 1000) on
## the MSigDB v7.5.1 gene sets, separately for
##   - differential gene expression ("Expression"), genes ranked by
##     -log10(p-value) * sign(log fold change), and
##   - differential gene usage/splicing ("Splicing"), genes ranked by
##     -log10(p-value).
## The example keeps the results with padj < 0.05 for the gene sets in
## 'exampleGeneSets' (205 gene set/source pairs, 196 gene sets).
##
## The shipped data are a FIXED SNAPSHOT. The input below is not public, so
## the data cannot be regenerated from public inputs; this script documents
## how they were made, adds the p-values to the snapshot and checks it against
## the fgsea results.
##
## Input (not shipped with the package, not public):
## 20_1_tcga_paired_fgsea.Rdata with the fgsea results 'tcgaDgeFsc' and
## 'tcgaDguFsc', lists by cancer type, for the TCGA results of
## Vitting-Seerup & Sandelin (2017),
## https://doi.org/10.1158/1541-7786.MCR-16-0459.
##
## The enrichment scores are fgsea's NES and are checked against the fgsea
## results. The row order does not matter: initializeList() sorts the input.
##
## Run from the root of the package source, after make-exampleGeneSets.R:
##   Rscript inst/scripts/make-exampleEnrichment.R \
##       path/to/20_1_tcga_paired_fgsea.Rdata
## and then inst/scripts/make-exampleGsList.R.

fgseaFile <- commandArgs(trailingOnly = TRUE)[1]
stopifnot(!is.na(fgseaFile), file.exists(fgseaFile))

load(fgseaFile) # tcgaDgeFsc, tcgaDguFsc
load(file.path("data", "exampleEnrichment.rda"))
load(file.path("data", "exampleGeneSets.rda"))

fgseaCoad <- rbind(
    data.frame(
        source = "Expression",
        as.data.frame(tcgaDgeFsc$COAD)[, c("gene_set", "pval", "padj", "NES")]
    ),
    data.frame(
        source = "Splicing",
        as.data.frame(tcgaDguFsc$COAD)[, c("gene_set", "pval", "padj", "NES")]
    )
)

## The example is exactly the significant results for its gene sets
significant <- fgseaCoad[fgseaCoad$padj < 0.05 & !is.na(fgseaCoad$padj) &
    fgseaCoad$gene_set %in% names(exampleGeneSets), ]
stopifnot(setequal(
    paste(significant$source, significant$gene_set),
    paste(exampleEnrichment$source, exampleEnrichment$pathway)
))

idx <- match(
    paste(exampleEnrichment$source, exampleEnrichment$pathway),
    paste(fgseaCoad$source, fgseaCoad$gene_set)
)
stopifnot(!anyNA(idx))
stopifnot(isTRUE(all.equal(
    exampleEnrichment$enrichment_score, fgseaCoad$NES[idx]
)))

exampleEnrichment <- tibble::tibble(
    source = exampleEnrichment$source,
    pathway = exampleEnrichment$pathway,
    enrichment_score = exampleEnrichment$enrichment_score,
    pval = fgseaCoad$pval[idx],
    padj = fgseaCoad$padj[idx]
)

save(
    exampleEnrichment,
    file = file.path("data", "exampleEnrichment.rda"),
    compress = "xz"
)
