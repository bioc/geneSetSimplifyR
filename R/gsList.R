#' @keywords internal
"_PACKAGE"

#' A Seurat object or NULL
#'
#' Class union for the `cluster` slot of [gsList-class]: `NULL` before
#' clustering, a `Seurat` object afterwards.
#' @importClassesFrom SeuratObject Seurat
#' @keywords internal
#' @noRd
setClassUnion("SeuratOrNULL", c("Seurat", "NULL"))

#' The gsList class
#'
#' @description A `gsList` holds the input and results of the geneSetSimplifyR
#'   workflow. It is created by [initializeList()], filled by
#'   [clusterGeneSets()] and [labelClusters()], or all at once by
#'   [geneSetSimplifyR()]. Use [extractTable()] to get the results as a table,
#'   and the accessors listed below for the other results.
#'
#' @slot membership A sparse matrix (`dgCMatrix`) with genes as rows and gene
#'   sets as columns; 1 if the gene is in the gene set. Get it with
#'   [getMembership()].
#' @slot enrichmentScore A data.frame with one row per gene set and source:
#'   `pathway`, `source`, `enrichment_score`, `pval`, `nlog10pval` and any
#'   other column supplied to [initializeList()].
#' @slot cluster `NULL` before clustering; then a Seurat object with the LSI,
#'   UMAP, SNN graph and the cluster of every gene set for each resolution
#'   (`GSEA_snn_res.<resolution>` metadata columns). Use [getEmbedding()],
#'   [getSNN()] and [extractTable()] to get them.
#' @slot labels A list with, for each resolution, the cluster labels
#'   (`labelsDefault`), the TF-IDF scores of the label candidates
#'   (`labelsTFIDF`) and the most central gene sets (`labelsCentrality`).
#' @slot metadata A list with parameters and results of the workflow, e.g.
#'   the number of nearest neighbors, the chosen resolution and silhouette
#'   scores. Use [getResolutions()] and [silhouetteScores()] to get the
#'   results per resolution.
#'
#' @return `gsList` objects are created by [initializeList()], not by calling
#'   the class generator directly. `show()` prints a summary of the object and
#'   returns it invisibly.
#'
#' @seealso [getResolutions()], [silhouetteScores()], [getEmbedding()],
#'   [getMembership()], [getSNN()], [extractTable()], [extractResolution()]
#'
#' @exportClass gsList
#' @examples
#' data(exampleGsList)
#' exampleGsList
gsList <- setClass(
    "gsList",
    slots = c(
        membership = "dgCMatrix",
        enrichmentScore = "data.frame",
        cluster = "SeuratOrNULL",
        labels = "list",
        metadata = "list"
    ),
    prototype = list(
        cluster = NULL,
        metadata = list()
    )
)

setValidity("gsList", function(object) {
    problems <- character(0)
    geneSetNames <- colnames(object@membership)

    if (ncol(object@membership) &&
        (is.null(geneSetNames) || anyDuplicated(geneSetNames))) {
        problems <- c(
            problems,
            "'membership' should have unique gene-set names as column names."
        )
    }

    enrichment <- object@enrichmentScore
    if (ncol(object@membership) || nrow(enrichment)) {
        if (!"pathway" %in% colnames(enrichment)) {
            problems <- c(
                problems, "'enrichmentScore' has no 'pathway' column."
            )
        } else if (!setequal(enrichment$pathway, geneSetNames)) {
            problems <- c(
                problems,
                paste(
                    "'enrichmentScore' and 'membership' should have the same",
                    "gene sets."
                )
            )
        }
    }

    if (!is.null(object@cluster) &&
        !identical(colnames(object@cluster), geneSetNames)) {
        problems <- c(
            problems,
            "'cluster' should hold the gene sets of 'membership', in order."
        )
    }

    if (length(problems)) problems else TRUE
})
