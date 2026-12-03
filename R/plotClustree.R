#' Plot cluster tree
#'
#' @description Graphs a clustering tree showing how the clusters of
#'   consecutive resolutions relate to each other: each node is a cluster
#'   (labeled with its top label), and edges show how many gene sets move
#'   from a cluster at one resolution to a cluster at the next. Use it to
#'   choose the resolution that balances simplicity with the preservation
#'   of biological meaning, and set it with [updateResolution()].
#'
#' @param x 'gsList' object with clusters and labels.
#' @param nodeAlpha Numeric value indicating the alpha of nodes
#' @param nodeTextSize Numeric value indicating node text size
#' @param nodeSizeRange Numeric vector with two values indicating the
#' minimum and maximum point size of nodes, respectively
#' @param edgeWidth Numeric value indicating the width of plotted edges
#' @param nodeTextAngle Numeric value indicating the rotation of node labels
#' @param resolutionsToPlot Resolutions to include in plot. Use NULL to plot
#'   all. Default is NULL
#'
#' @return A ggplot2 object
#' @export
#'
#' @examples
#' data(exampleGsList)
#' plotClustree(exampleGsList)
plotClustree <- function(
    x,
    nodeAlpha = 1,
    nodeTextSize = 2.5,
    nodeSizeRange = c(4, 20),
    edgeWidth = 0.7,
    nodeTextAngle = 30,
    resolutionsToPlot = NULL
    ) {
    checkGsList(x)

    resolutions <- availableResolutionColumns(x)

    if(!is.null(resolutionsToPlot)) {
        resolutionsToUse <- resolutionColumnName(resolutionsToPlot)

        if(! all(resolutionsToUse %in% resolutions)) {
            stop(
                "All 'resolutionsToPlot' must be among the resolutions ",
                "analyzed: ",
                toString(sub("^GSEA_snn_res\\.", "", resolutions)), "."
            )
        }

        notToAnalyze <- setdiff(resolutions, resolutionsToUse)

        resolutions <- intersect(resolutions, resolutionsToUse)

        x@cluster@meta.data[,notToAnalyze] <-list(NULL)

    }

    for (resolution in resolutions) {
        ### Top label per cluster, keyed by its cluster id
        labelMap <-
            x@labels[[resolution]][["labelsDefault"]] %>%
            dplyr::group_by(cluster) %>%
            dplyr::slice_max(weighted_score, with_ties = FALSE) %>%
            dplyr::ungroup() %>%
            dplyr::mutate(label = paste0(cluster, ": ", label)) %>%
            dplyr::select(cluster, label)

        ### Match labels to levels by cluster id; level order need not be
        ### numeric
        clusterFactor <- x@cluster@meta.data[[resolution]]
        matchedLabels <- labelMap$label[
            match(as.character(levels(clusterFactor)),
                as.character(labelMap$cluster))
        ]

        ### Fall back to the raw cluster id for any level without a label
        missingLabel <- is.na(matchedLabels)
        matchedLabels[missingLabel] <- levels(clusterFactor)[missingLabel]

        levels(clusterFactor) <- matchedLabels
        x@cluster@meta.data[[resolution]] <- clusterFactor
    }
    p <- clustree::clustree(
        x@cluster,
        prefix = "GSEA_snn_res.",
        label_nodes = TRUE,
        node_alpha = nodeAlpha,
        node_text_size = nodeTextSize,
        node_size_range = nodeSizeRange,
        edge_width = edgeWidth,
        node_text_angle = nodeTextAngle
    )

    # clustree's edge color scale names its guide ("edge_colourbar"), which
    # ggplot2 can only find when ggraph is attached. Use the guide object itself
    # so the plot prints without changing the user's search path.
    for (scale in p$scales$scales) {
        if (any(grepl("^edge_colour", scale$aesthetics)) &&
            is.character(scale$guide) && scale$guide == "edge_colourbar") {
            scale$guide <- ggraph::guide_edge_colourbar()
        }
    }

    return(p)
}
