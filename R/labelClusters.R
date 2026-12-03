#' Label clusters in clustered gene sets list object
#'
#' @param x 'gsList' object that has been clustered with the
#'   'clusterGeneSets()' function.
#' @param stopWords Vector with stop words: label candidates containing one of
#'   them are not used. The default is [geneSetSimplifyR::stopWords]. To add
#'   new stop words use
#'   `c(geneSetSimplifyR::stopWords, "new word 1", "new word 2")`.
#' @param nLabels Number of top labels to keep. Default to 10
#' @param removeFirstWord Logical. If TRUE, strip the first word (everything
#'   before the first underscore or space) from the text each label is made
#'   from: the description of the gene set when one was given to
#'   [initializeList()], otherwise its name. Useful for MSigDB-style names
#'   where the first word is an author or database prefix (e.g. "GOBP",
#'   "HALLMARK", "SCHLOSSER"); leave it `FALSE` for term names such as
#'   "DNA replication". Default: FALSE.
#' @param verbose a logic indicating whether to print progress statements.
#'   Defaults to TRUE.
#'
#' @details The label of a cluster is a bigram (two-word phrase) of the text
#'   of its gene sets: the 'description' given to [initializeList()] or else
#'   the gene-set name, with underscores read as spaces. Hyphenated words are
#'   kept together. Every bigram is scored by its term frequency-inverse
#'   document frequency (TF-IDF), with each cluster as a document, plus the
#'   betweenness centrality in the SNN graph of the most central gene set it
#'   comes from; both are scaled to `[0, 1]` per cluster. The bigram with the
#'   highest score is the label. Clusters with the same top label get their
#'   second label appended, then their id.
#'
#'   Ties are broken alphabetically. They are common in small clusters of
#'   unrelated gene sets: when every bigram occurs once and only in that
#'   cluster, all have the same TF-IDF, and when the gene sets are all
#'   directly linked, their centrality is 0. Such labels (e.g. "A Del" from
#'   "INFLUENZA_A_DEL_NS1") say little; correct them with
#'   [updateClusterLabels()] or choose a lower resolution.
#'
#'   Words are lowercased before counting, so "DNA Replication" and "DNA
#'   replication" are the same label candidate, and labels are shown with a
#'   capital first letter per word ("Dna Replication"). Acronyms and any other
#'   label can be corrected with [updateClusterLabels()].
#'
#'   Gene sets named by database ids (e.g. `GO:0006260`) give labels such as
#'   "Go 0006260". If most label texts look like ids, a warning suggests adding
#'   a 'description' column with the term names to `geneSetsDF` in
#'   [initializeList()].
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

        if (is.null(x@cluster)) {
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

        labelTexts <- geneSetLabelText(x)
        if (mean(looksLikeId(labelTexts)) > 0.5) {
            warning(
                "Most gene-set names look like ids (e.g. ",
                quoteAndCollapse(utils::head(
                    labelTexts[looksLikeId(labelTexts)], 2
                )),
                "), so the labels made from them will be ids too. Add a ",
                "'description' column with the term names to 'geneSetsDF' ",
                "in initializeList() (see ?initializeList).",
                call. = FALSE
            )
        }

        if(verbose) {
            message("Generating labels for clusters...")
        }

        x@labels <- list()

        resolutions <- availableResolutionColumns(x)

        for (i in resolutions) {
            x@labels[[i]] <- list()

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
