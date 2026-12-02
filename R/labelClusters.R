#' Label clusters in clustered gene sets list object
#'
#' @param x 'gsList' object that has been clustered with the
#'   'clusterGeneSets()' function.
#' @param stopWords Vector with stop words. The default vector can be viewed
#'   with data(stopWords). To add new stop words 'stopWords <-
#'   c(geneSetSimplifyR::stopWords, 'new word 1', 'new word 2', ...)
#' @param nLabels Number of top labels to keep. Default to 10
#' @param removeFirstWord Logical. If TRUE, strip the first word (everything
#'   before the first underscore) from each gene-set name before generating
#'   bigram tokens. Useful for MSigDB-style names where the first token is an
#'   author or database prefix (e.g. "GOBP", "GOMF", "HALLMARK"). Default:
#'   FALSE.
#' @param verbose a logic indicating whether to print progress statements.
#'   Defaults to TRUE.
#'
#' @return 'gsList' object with labeled clusters for all clustered resolutions.
#' @export
#'
#' @examples
#' data(exampleGsList)
#' # Relabel the shipped example, e.g. with extra stop words
#' gsListObject <- labelClusters(
#'     exampleGsList,
#'     stopWords = c(stopWords, "regulation"),
#'     verbose = FALSE
#' )
labelClusters <-
    function(
        x,
        stopWords = geneSetSimplifyR::stopWords,
        nLabels = 10,
        removeFirstWord = FALSE,
        verbose = TRUE
    ) {

        if (!inherits(x, "gsList")) {
            stop("'x' should be a gsList object.")
        }

        if (length(x@cluster) == 0) {
            stop("No clustering performed for 'x'. ",
                "Please run 'clusterGeneSets()' first.")
        }

        if (is.null(stopWords)) {
            stopWords <- character(0)
        }
        if (!is.character(stopWords)) {
            stop("'stopWords' should be a character vector.")
        }

        if (!is.numeric(nLabels) || length(nLabels) != 1L || nLabels < 1) {
            stop("'nLabels' should be a single positive number.")
        }

        if(verbose) {
            message("Generating labels for clusters...")
        }

        x@labels <- list()

        resolutions <- availableResolutionColumns(x)

        for (i in resolutions) {
            x@labels[[i]] <- list()

            Seurat::Idents(x@cluster) <-
                x@cluster@meta.data[[i]]

            x <-
                getLabels(
                    x = x,
                    stopWords = stopWords,
                    clusterResolution = i,
                    nLabels = nLabels,
                    removeFirstWord = removeFirstWord
                )

            if(verbose) {
                message("Labels created for ", i)
            }
        }

        defaultResolutionColumn <-
            x@cluster@meta.data$best_cluster_res[1]

        ### Read ids from meta.data so a labeled object can be labeled again
        Seurat::Idents(x@cluster) <-
            x@cluster@meta.data[[defaultResolutionColumn]]
        currentClusters <- x@cluster@active.ident
        currentClusterLabels <- levels(currentClusters)

        ### Sanity check: every labeled cluster must exist in the active
        ### identity
        labeledClusters <- as.character(unique(
            x@labels[[defaultResolutionColumn]][[
                "labelsDefault"
            ]]$cluster
        ))
        if( ! all(labeledClusters %in% currentClusterLabels) ){
            stop(
                'something went wrong with the label transfer. ',
                'Contact developer'
            )
        }

        ### Aligned by cluster id; clusters without a label keep their bare id
        ### rather than becoming NA (see alignedClusterLabels()).
        defaultLabels <- alignedClusterLabels(
            x = x,
            resolutionColumn = defaultResolutionColumn,
            clusterIds = currentClusterLabels,
            removeClusterId = FALSE
        )

        unlabeled <- setdiff(currentClusterLabels, labeledClusters)
        if( length(unlabeled) && verbose ) {
            message(
                "No label could be generated for cluster(s) ",
                toString(unlabeled),
                "; they keep their cluster id as label."
            )
        }

        x@cluster@active.ident <- relabelFactor(
            x = currentClusters,
            from = currentClusterLabels,
            to = defaultLabels
        )

        x@metadata$active_resolution <- defaultResolutionColumn
        x@metadata$n_labels <- nLabels
        x@metadata$remove_first_word <- removeFirstWord
        x@metadata$stop_words <- stopWords
        x@metadata$labeled_at <- Sys.time()

        if(verbose) {
            message("Labeling of clusters DONE")
        }

        return(x)
    }
