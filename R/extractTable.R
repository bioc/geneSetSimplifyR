#' Extract summary table of clustering
#'
#' @param x 'gsList' object with clusters and labels.
#' @param resolution Numeric. Resolution to extract the table for. Default
#'   `NULL` uses the active resolution: the optimal resolution found by
#'   `clusterGeneSets()`, or the one last set with `updateResolution()` or
#'   `updateClusterLabels()`.
#' @param summarize Logical indicating whether to summarize the table by
#'   cluster (and source). Default is TRUE.
#' @param removeClusterId Logical, if TRUE the cluster number will be removed
#'   from each cluster label. Default: TRUE.
#'
#' @return A data.frame. With `summarize = TRUE`, one row per cluster and
#'   source with the mean and standard deviation of the enrichment score
#'   (ignoring missing values) and the number of gene sets. With
#'   `summarize = FALSE`, one row per gene set and source with all columns of
#'   the 'enrichmentScore' slot plus its `cluster`; if a cluster label was
#'   changed with `updateClusterLabels()`, the original label is given in
#'   `initial_cluster_label`.
#' @export
#'
#' @examples
#' data(exampleGsList)
#' extractTable(exampleGsList)
#' head(extractTable(exampleGsList, resolution = 0.6, summarize = FALSE))
extractTable <- function(
    x,
    resolution = NULL,
    summarize = TRUE,
    removeClusterId = TRUE
    ) {

    checkGsList(x)

    resolutionColumn <- resolveResolutionColumn(x, resolution)

    x <- changeUsedResolution(
        x = x,
        resolution = resolution,
        removeClusterId = removeClusterId
    )

    clusterDF <- data.frame(
        pathway = names(x@cluster@active.ident),
        cluster = as.character(x@cluster@active.ident),
        stringsAsFactors = FALSE
    )

    ### Add original label
    labelsDefault <- x@labels[[resolutionColumn]]$labelsDefault
    if (!summarize && 'org_label' %in% colnames(labelsDefault)) {
        clusterIds <- as.character(
            x@cluster@meta.data[[resolutionColumn]]
        )
        names(clusterIds) <- rownames(x@cluster@meta.data)

        originalLabels <- labelsDefault %>%
            dplyr::group_by(cluster) %>%
            dplyr::slice_max(weighted_score, n = 1, with_ties = FALSE) %>%
            dplyr::ungroup()

        clusterDF$initial_cluster_label <- originalLabels$org_label[match(
            clusterIds[clusterDF$pathway],
            as.character(originalLabels$cluster)
        )]
    }

    ### Keep the cluster order of the plots (numeric cluster id)
    clusterOrder <- levels(x@cluster@active.ident)

    clusterScores <-
        x@enrichmentScore %>%
        dplyr::inner_join(
            y = clusterDF,
            by = "pathway"
        ) %>%
        dplyr::arrange(match(cluster, clusterOrder))

    if( summarize ) {
        clusterScores <-
            clusterScores %>%
            dplyr::group_by(source, cluster) %>%
            dplyr::summarise(
                `enrichment mean` = round(
                    summarizeScores(enrichment_score, mean), digits = 2
                ),
                `enrichment sd` = round(
                    summarizeScores(enrichment_score, stats::sd), digits = 2
                ),
                genesets = dplyr::n(),
                .groups = 'drop'
            ) %>%
            dplyr::arrange(match(cluster, clusterOrder))
    }

    return(as.data.frame(clusterScores))
}
