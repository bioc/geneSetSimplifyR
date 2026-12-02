#' Example clustered and labeled gene sets
#'
#' A 'gsList' object made with `geneSetSimplifyR(exampleGeneSets,
#' exampleEnrichment, removeFirstWord = TRUE)`: 196 gene sets from 2 sources
#' ("Expression" and "Splicing") clustered at 10 resolutions. Use it to try the
#' plotting and table functions without running the workflow. The script that
#' creates it is in `inst/scripts/make-exampleGsList.R`.
#'
#' @format A 'gsList' object (see [gsList-class]).
#' @source Made from `exampleGeneSets` and `exampleEnrichment`.
#' @usage data(exampleGsList)
"exampleGsList"

#' Example Enrichment Results
#'
#' fgsea results for the TCGA colon adenocarcinoma data analyzed in
#' Vitting-Seerup & Sandelin (2017), where gene-set enrichment was done both
#' for differentially expressed genes ("Expression") and differentially
#' spliced genes ("Splicing"). Only gene sets with an adjusted p-value below
#' 0.05 are included, a subset of 196 gene sets.
#'
#' @format A tibble with 205 rows (one per gene set and source) and 5 columns:
#' \describe{
#'   \item{source}{The analysis the gene set was found in: "Expression" or
#'     "Splicing".}
#'   \item{pathway}{The gene set name.}
#'   \item{enrichment_score}{Normalized enrichment score (NES) from fgsea.}
#'   \item{pval}{p-value from fgsea.}
#'   \item{padj}{Benjamini-Hochberg adjusted p-value from fgsea.}
#' }
#' @details The data are a fixed snapshot. The fgsea results they were taken
#'   from are not public, so they cannot be regenerated from public inputs;
#'   `inst/scripts/make-exampleEnrichment.R` documents how they were made and
#'   checks the snapshot against those results.
#' @source Computed with `fgsea::fgseaMultilevel()` and MSigDB v7.5.1 gene
#'   sets on the TCGA results of Vitting-Seerup K, Sandelin A. The Landscape
#'   of Isoform Switches in Human Cancers. Mol Cancer Res. 2017;15(9):1206-1220.
#'   \doi{10.1158/1541-7786.MCR-16-0459}. See
#'   `inst/scripts/make-exampleEnrichment.R`.
#' @usage data(exampleEnrichment)
"exampleEnrichment"

#' Example Gene Sets
#'
#' The 196 gene sets that are significant in `exampleEnrichment`, as a named
#' list where the names are the gene-set names and each element holds the gene
#' symbols of that gene set.
#'
#' @format A named list of 196 character vectors of human gene symbols.
#' @details The data are a fixed snapshot: the list of genes tested in the
#'   enrichment analysis was not kept, so the restriction cannot be redone
#'   from public inputs. `inst/scripts/make-exampleGeneSets.R` rebuilds the
#'   gene sets from MSigDB v7.5.1 restricted to the genes of the snapshot.
#'
#'   **License.** MSigDB v7.5.1 gene sets are distributed under the Creative
#'   Commons Attribution 4.0 International license (CC BY 4.0), except some
#'   collections with further restrictions (KEGG, BioCarta and AAAS/STKE).
#'   None of those are included: KEGG gene sets were removed, and the example
#'   has no BioCarta or STKE gene sets. See
#'   <https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp>.
#' @source Human gene sets from the Molecular Signatures Database (MSigDB)
#'   v7.5.1 (R package msigdbr 7.5.1): the Hallmark collection, the C2 curated
#'   collection (chemical and genetic perturbations, Reactome and
#'   WikiPathways) and the C5 Gene Ontology collection. Each gene set is
#'   restricted to the genes tested in the enrichment analysis of
#'   `exampleEnrichment`. See `inst/scripts/make-exampleGeneSets.R`.
#'   <https://www.gsea-msigdb.org/gsea/msigdb>
#' @usage data(exampleGeneSets)
"exampleGeneSets"

#' Stop Words
#'
#' Words ignored when labeling clusters: bigrams (two-word label candidates)
#' containing one of these words are not used as labels. The list holds only
#' generic words, so it suits any gene-set collection:
#' \itemize{
#'   \item common English words: "of", "to", "from", "by", "at", "in", "for",
#'     "with", "via", "into", "along", "and", "or", "on", "the";
#'   \item prefixes of gene-set collections in MSigDB names: "gobp", "gomf",
#'     "gocc", "hp", "kegg", "reactome", "wp", "biocarta", "pid", "hallmark",
#'     "gcnp";
#'   \item the direction suffixes "up" and "dn" and the word "vs" of MSigDB
#'     gene-set names.
#' }
#' Author names that start MSigDB gene-set names (e.g. "SCHLOSSER" in
#' "SCHLOSSER_SERUM_RESPONSE_DN") are not stop words; use
#' `removeFirstWord = TRUE` in [labelClusters()] to leave them out. Add words
#' that are uninformative for your gene sets with
#' `c(stopWords, "word 1", "word 2")`.
#'
#' @format A character vector of 29 lower-case words.
#' @return A character vector, used as the default `stopWords` of
#'   [labelClusters()] and [geneSetSimplifyR()].
#' @source Curated by the package authors.
#' @export
#' @examples
#' stopWords
#' # Add your own stop words
#' myStopWords <- c(stopWords, "regulation", "response")
stopWords <- c(
    "of", "to", "from", "by", "at", "in", "for", "with", "via", "into",
    "along", "and", "or", "on", "the",
    "gobp", "gomf", "gocc", "hp", "kegg", "reactome", "wp", "biocarta", "pid",
    "hallmark", "gcnp",
    "up", "dn", "vs"
)
