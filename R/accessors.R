#' Get the results of a gsList
#'
#' @description Accessors for the results stored in a [gsList-class] object:
#'   \itemize{
#'     \item `getResolutions()`: one row per clustered resolution, with its
#'       number of clusters and silhouette scores.
#'     \item `silhouetteScores()`: the silhouette score of each resolution.
#'     \item `getEmbedding()`: the UMAP or LSI coordinates of the gene sets.
#'     \item `getMembership()`: the sparse gene x gene-set membership matrix.
#'   }
#'   See also [getSNN()] for the shared nearest neighbor graph,
#'   [extractTable()] for the clusters and labels, and [extractResolution()]
#'   for the resolution in use.
#'
#' @param x A 'gsList' object. `getMembership()` accepts any 'gsList'; the
#'   other accessors need one clustered with [clusterGeneSets()].
#' @param type For `silhouetteScores()`: `"cluster"` (default) for the mean of
#'   the per-cluster average silhouette widths, which `clusterGeneSets()` uses
#'   to select the resolution, or `"geneSet"` for the mean over all gene sets.
#'   For `getEmbedding()`: `"umap"` (default) or `"lsi"`.
#'
#' @return
#'   \itemize{
#'     \item `getResolutions()`: a data.frame with columns `resolution`,
#'       `nClusters`, `silhouette` (per-cluster mean), `silhouetteGeneSets`
#'       (mean over gene sets), `best` (`TRUE` for the resolution with the
#'       highest silhouette score) and `active` (`TRUE` for the resolution
#'       used by default, see [updateResolution()]).
#'     \item `silhouetteScores()`: a numeric vector named by resolution.
#'     \item `getEmbedding()`: a matrix with one row per gene set. For
#'       `"lsi"`, the LSI dimensions used for clustering: dimension 2 to the
#'       elbow of the scree curve.
#'     \item `getMembership()`: a `dgCMatrix` with genes as rows and gene sets
#'       as columns; 1 if the gene is in the gene set.
#'   }
#'
#' @name gsList-accessors
#' @seealso [clusterGeneSets()], [getSNN()], [extractTable()]
#'
#' @examples
#' data(exampleGsList)
#' getResolutions(exampleGsList)
#' silhouetteScores(exampleGsList)
#' head(getEmbedding(exampleGsList, "umap"))
#' dim(getEmbedding(exampleGsList, "lsi"))
#' getMembership(exampleGsList)[1:5, 1:3]
NULL

#' @rdname gsList-accessors
#' @export
getResolutions <- function(x) {
    checkGsList(x, needLabels = FALSE)

    meta <- x@metadata
    resolutions <- meta$resolutions_tested
    nClusters <- vapply(resolutions, function(localRes) {
        nlevels(x@cluster@meta.data[[resolutionColumnName(localRes)]])
    }, integer(1))
    silhouette <- unname(meta$silhouette_scores)
    best <- seq_along(resolutions) ==
        if (all(is.na(silhouette))) 1L else which.max(silhouette)

    data.frame(
        resolution = resolutions,
        nClusters = nClusters,
        silhouette = silhouette,
        silhouetteGeneSets = unname(meta$silhouette_scores_genesets),
        best = best,
        active = resolutions == extractResolution(x)
    )
}

#' @rdname gsList-accessors
#' @export
silhouetteScores <- function(x, type = c("cluster", "geneSet")) {
    checkGsList(x, needLabels = FALSE)
    type <- match.arg(type)

    switch(
        type,
        cluster = x@metadata$silhouette_scores,
        geneSet = x@metadata$silhouette_scores_genesets
    )
}

#' @rdname gsList-accessors
#' @export
getEmbedding <- function(x, type = c("umap", "lsi")) {
    checkGsList(x, needLabels = FALSE)
    type <- match.arg(type)

    embedding <- SeuratObject::Embeddings(x@cluster, reduction = type)
    if (type == "lsi") {
        embedding <- embedding[
            , 2:x@metadata$lsi_elbow_cutoff, drop = FALSE
        ]
    }
    embedding
}

#' @rdname gsList-accessors
#' @export
getMembership <- function(x) {
    if (!inherits(x, "gsList")) {
        stop("'x' should be a gsList object.")
    }
    x@membership
}
