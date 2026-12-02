#' Plot label information for a particular cluster
#'
#' @description Shows why a cluster got its label: the top label candidates
#'   with their combined and TF-IDF scores, the most central gene sets, the
#'   most frequent words and genes, and the largest gene sets of the cluster.
#'   Labels are the original ones from `labelClusters()`, also after a rename
#'   with `updateClusterLabels()`. Gene sets are shown by their description
#'   when one was given to [initializeList()], otherwise by their name.
#'
#' @param x 'gsList' object that has been clustered and labeled.
#' @param clusterNumber Which cluster to plot, given by its cluster number.
#' @param resolution The cluster resolution to plot. Default `NULL` uses the
#'   active resolution: the optimal resolution found by `clusterGeneSets()`, or
#'   the one last set with `updateResolution()` or `updateClusterLabels()`.
#' @param nLabels The number of labels to plot. Default to 5
#' @param maxChar The max number of characters of labels shown in plot. Longer
#'   labels will be truncated using "...". Defaults to 50
#'
#' @return a ggplot2 object.
#' @export
#'
#' @examples
#' data(exampleGsList)
#' plotClusterLabels(exampleGsList, clusterNumber = 0)
plotClusterLabels <- function(
    x,
    clusterNumber,
    resolution = NULL,
    nLabels = 5,
    maxChar = 50
    ) {
    checkGsList(x)

    resolutionColumn <- resolveResolutionColumn(x, resolution)

    clusterIds <- levels(x@cluster@meta.data[[resolutionColumn]])
    if (missing(clusterNumber) || length(clusterNumber) != 1L ||
        !as.character(clusterNumber) %in% clusterIds) {
        stop(
            "'clusterNumber' should be one of the clusters at resolution ",
            sub("^GSEA_snn_res\\.", "", resolutionColumn), ": ",
            toString(clusterIds), "."
        )
    }

    # Description of each gene set if given, else its name
    labelTexts <- geneSetLabelText(x)

    {
        ### The TF-IDF panel shows the automatic labels, not renamed ones
        if( 'org_label' %in%
            colnames(x@labels[[resolutionColumn]]$labelsDefault) ) {
            x@labels[[resolutionColumn]]$labelsDefault$label <-
                x@labels[[resolutionColumn]]$labelsDefault$org_label
        }

        localIntegrated <-
            x@labels[[resolutionColumn]]$labelsDefault %>%
            # rows added by updateClusterLabels() have no automatic label or
            # score
            dplyr::filter(cluster == clusterNumber, !is.na(label)) %>%
            dplyr::rename(value = weighted_score) %>%
            dplyr::mutate(
                label = factor(label, levels=unique(label)),
                measure = 'Label Weighted TF IDF',
                index = seq_len(dplyr::n())
            ) %>%
            dplyr::filter(index <= nLabels) %>%
            dplyr::select(
                label,
                value,
                measure
            )

        localTFIDF <-
            x@labels[[resolutionColumn]]$labelsTFIDF %>%
            dplyr::filter(cluster == clusterNumber) %>%
            dplyr::rename(value = tf_idf) %>%
            dplyr::mutate(
                label = factor(label, levels=unique(label)),
                measure = 'Label TF IDF',
                index = seq_len(dplyr::n())
            ) %>%
            dplyr::filter(index <= nLabels) %>%
            dplyr::select(
                label,
                value,
                measure
            )

        localCentrality <-
            x@labels[[resolutionColumn]]$labelsCentrality %>%
            dplyr::filter(cluster == clusterNumber) %>%
            dplyr::mutate(label = unname(labelTexts[geneset])) %>%
            dplyr::rename(value = centrality_score) %>%
            dplyr::mutate(
                label = factor(label, levels=unique(label)),
                measure = 'Gene Set Centrality Score',
                index = seq_len(dplyr::n())
            ) %>%
            dplyr::filter(index <= nLabels) %>%
            dplyr::select(
                label,
                value,
                measure
            )

        clusterMeta <- x@cluster@meta.data
        gsInCluster <- clusterMeta$gene_set[
            as.character(clusterMeta[[resolutionColumn]]) ==
                as.character(clusterNumber)
        ]

        # drop = FALSE keeps this a matrix for a single-gene-set cluster
        clusterMembership <- x@membership[, gsInCluster, drop = FALSE]

        localGsSize <-
            tibble::tibble(
                label = unname(labelTexts[gsInCluster]),
                value = Matrix::colSums(clusterMembership),
                measure = 'Gene Set Size'
            ) %>%
            dplyr::slice_max(order_by = value, n=nLabels) %>%
            dplyr::mutate(
                label = factor(label, levels=unique(label) ),
            )

        # Number of gene sets of the cluster that contain each gene; ties in
        # gene-name order
        geneCounts <- Matrix::rowSums(clusterMembership)
        geneCounts <- geneCounts[geneCounts > 0]
        localGeneFreq <- utils::head(
            geneCounts[order(-geneCounts, names(geneCounts), method = "radix")],
            n = nLabels
        )
        localGeneFreqDf <-
            tibble::tibble(
                label = names(localGeneFreq),
                value = as.numeric(localGeneFreq),
                measure = 'Gene Frequency'
            ) %>%
            dplyr::mutate(
                label = factor(label, levels=unique(label) ),
            )

        ### Words of the label texts, prepared as in labelClusters()
        labelSettings <- labelingSettings(x)
        nameWords <- stringr::str_replace_all(
            labelTexts[gsInCluster], "_", " "
        )
        if (labelSettings$removeFirstWord) {
            nameWords <- stringr::str_remove(nameWords, "^\\S+\\s*")
        }

        topWords <-
            nameWords %>%
            stringr::str_split(pattern = ' ') %>%
            unlist() %>%
            tolower() %>%
            tibble::tibble(words = .) %>%
            dplyr::filter(nzchar(words)) %>%
            dplyr::anti_join(
                x = .,
                y = tibble::tibble(words = tolower(labelSettings$stopWords)),
                by = 'words'
            ) %>%
            dplyr::group_by(words) %>%
            dplyr::summarise(
                value = dplyr::n(),
                .groups = 'drop'
            ) %>%
            dplyr::slice_max(order_by = value, n=nLabels) %>%
            dplyr::rename(label = words) %>%
            dplyr::mutate(
                measure = 'Word Frequency',
                label = factor(label, levels=unique(label) ),
            )


        jointData <-
            dplyr::bind_rows(
                localIntegrated,
                localTFIDF,
                localCentrality,
                localGsSize,
                localGeneFreqDf,
                topWords
            ) %>%
            dplyr::mutate(
                measure = factor(
                    measure,
                    levels = c(
                        'Label Weighted TF IDF',
                        'Word Frequency',
                        'Gene Set Centrality Score',
                        'Label TF IDF',
                        'Gene Frequency',
                        'Gene Set Size'
                    )
                )
            )

        ### Shorten long gene-set names, keeping the factor order
        factorOrder <- match(
            levels(jointData$label), jointData$label
        )
        jointData$label <- cutGeneSetName(
            aVec = as.character( jointData$label ),
            maxChar=maxChar
        )
        jointData$label <- factor(
            jointData$label,
            levels = unique(jointData$label[factorOrder])
        )

    }

    ### Order the bars by value. Ties keep the order of the label tables, so
    ### the top bar of 'Label Weighted TF IDF' is the label the cluster got.
    jointData <- jointData %>%
        dplyr::filter(value != 0) %>%
        dplyr::mutate(tableOrder = seq_len(dplyr::n())) %>%
        dplyr::group_by(measure) %>%
        dplyr::arrange(dplyr::desc(value), tableOrder, .by_group = TRUE) %>%
        dplyr::mutate(sortKey = -seq_len(dplyr::n())) %>%
        dplyr::ungroup()

    p1 <-
        jointData %>%
        ggplot(aes(
            x=tidytext::reorder_within(label, sortKey, measure),
            y=value
        )) +
        geom_bar(stat="identity", position='dodge') +
        facet_wrap(~measure, ncol=3, scales = 'free') +
        tidytext::scale_x_reordered() +
        coord_flip() +
        theme_bw() +
        labs(
            x = NULL,
            y = NULL
        )

    return(p1)
}

#' Settings used by labelClusters()
#'
#' @param x A labeled 'gsList' object.
#' @return A list with `removeFirstWord` and `stopWords`.
#' @keywords internal
#' @noRd
labelingSettings <- function(x) {
    meta <- x@metadata
    list(
        removeFirstWord = isTRUE(meta$remove_first_word),
        stopWords = if (is.null(meta$stop_words)) {
            geneSetSimplifyR::stopWords
        } else {
            meta$stop_words
        }
    )
}
