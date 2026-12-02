#' Get labels for cluster resolution
#'
#' Labels every cluster of one resolution: the label candidates are the
#' bigrams (two-word phrases) of the gene-set label texts (see
#' `geneSetLabelText()`), scored by their TF-IDF in the cluster and by the
#' centrality in the SNN graph of the gene sets they come from.
#'
#' @param x 'gsList' object with clustered gene sets
#' @param stopWords Vector with stop words. Default is
#'   `geneSetSimplifyR::stopWords`.
#' @param clusterResolution Resolution to label.
#' @param nLabels Number of top labels to keep. Default to 10
#' @param removeFirstWord Logical. If TRUE, strip the first word from each
#'   label text before generating bigram tokens.
#'
#' @return 'gsList' object with labels for selected resolution
#' @keywords internal
#' @noRd
getLabels <- function(
    x,
    stopWords,
    clusterResolution,
    nLabels = 10,
    removeFirstWord = FALSE
) {
    seuratObj <- x@cluster
    geneSetIds <- rownames(seuratObj@meta.data)
    # Cluster ids are consecutive and start at 0 (see numericClusterFactor())
    clusterOf <- as.numeric(as.character(
        seuratObj@meta.data[[clusterResolution]]
    ))

    bigrams <- geneSetBigrams(
        geneSetIds = geneSetIds,
        texts = geneSetLabelText(x)[geneSetIds],
        clusterOf = clusterOf,
        removeFirstWord = removeFirstWord
    )
    centrality <- clusterCentrality(
        snn = seuratObj@graphs[["GSEA_snn"]],
        geneSetIds = geneSetIds,
        clusterOf = clusterOf
    )

    x@labels[[clusterResolution]][["labelsCentrality"]] <-
        topPerCluster(centrality, "centrality_score", nLabels)

    tfidf <- labelTfIdf(bigrams, stopWords)
    x@labels[[clusterResolution]][["labelsTFIDF"]] <-
        topPerCluster(tfidf, "tf_idf", nLabels)

    labelsDefault <-
        combineLabelScores(bigrams, tfidf, centrality) %>%
        topPerCluster("weighted_score", nLabels) %>%
        dplyr::select(label, cluster, weighted_score) %>%
        deduplicateLabels()

    x@labels[[clusterResolution]][["labelsDefault"]] <- labelsDefault

    return(x)
}

#' Text the labels of the gene sets are made from
#'
#' The `description` column of the enrichment table when it is given for a gene
#' set (e.g. the term name of a GO id), otherwise the gene-set name.
#'
#' @param x A 'gsList' object.
#' @return A character vector named by gene set.
#' @keywords internal
#' @noRd
geneSetLabelText <- function(x) {
    geneSetIds <- colnames(x@membership)
    texts <- stats::setNames(geneSetIds, geneSetIds)

    enrichment <- x@enrichmentScore
    if ("description" %in% colnames(enrichment)) {
        hasDescription <- !is.na(enrichment$description) &
            nzchar(trimws(enrichment$description))
        described <- enrichment[hasDescription, , drop = FALSE]
        described <- described[!duplicated(described$pathway), , drop = FALSE]
        texts[described$pathway] <- described$description
    }

    texts
}

#' Bigrams of the gene-set label texts
#'
#' Underscores are read as spaces, and hyphens inside words are kept (e.g.
#' "N-linked glycosylation" is one bigram). Tokens are lowercased, so the same
#' phrase in different case is counted once. A text of one word gives that
#' word.
#'
#' @param geneSetIds Gene-set ids.
#' @param texts Their label texts.
#' @param clusterOf Their clusters.
#' @param removeFirstWord Logical; drop the first word of each text.
#' @return A tibble with `geneset`, `label` and `cluster`, ordered by cluster.
#' @keywords internal
#' @noRd
geneSetBigrams <- function(geneSetIds, texts, clusterOf, removeFirstWord) {
    # A letters-only placeholder, so the tokenizer does not split on hyphens
    hyphen <- "zzhyphenzz"

    tokenSource <- stringr::str_replace_all(texts, "_", " ")
    if (removeFirstWord) {
        tokenSource <- stringr::str_remove(tokenSource, "^\\S+\\s*")
    }
    tokenSource <- stringr::str_squish(tokenSource)
    tokenSource <- gsub(
        "(?<=[[:alnum:]])-(?=[[:alnum:]])", hyphen, tokenSource, perl = TRUE
    )

    bigrams <- tibble::tibble(
        geneset = unname(geneSetIds),
        tokenSource = unname(tokenSource),
        cluster = clusterOf
    ) %>%
        # drop texts left empty after stripping
        dplyr::filter(tokenSource != "") %>%
        tidytext::unnest_tokens(
            label, tokenSource, token = "ngrams", n = 2, drop = FALSE
        ) %>%
        # one-word texts can't form a bigram (label is NA); fall back to the
        # word itself so informative one-word gene sets are still labeled
        dplyr::mutate(
            label = dplyr::coalesce(label, stringr::str_to_lower(tokenSource)),
            label = capitalizeWords(gsub(hyphen, "-", label, fixed = TRUE))
        ) %>%
        dplyr::select(geneset, label, cluster)

    # Cluster by cluster, keeping the order of the gene sets in each
    bigrams[order(bigrams$cluster, method = "radix"), , drop = FALSE]
}

#' Capitalize the first letter of every space-separated word
#'
#' Like `stringr::str_to_title()` on lowercase text, but a hyphenated word
#' keeps one capital ("N-linked", not "N-Linked").
#'
#' @param x A character vector.
#' @return The capitalized vector.
#' @keywords internal
#' @noRd
capitalizeWords <- function(x) {
    gsub("(^|\\s)([[:alpha:]])", "\\1\\U\\2", x, perl = TRUE)
}

#' Betweenness centrality of the gene sets within their cluster
#'
#' Computed on the sub-graph of the sparse SNN graph spanned by each cluster,
#' with distance `1 / SNN` along the edges.
#'
#' @param snn The SNN graph.
#' @param geneSetIds Gene-set ids, in the order of `clusterOf`.
#' @param clusterOf Their clusters.
#' @return A tibble with `cluster`, `geneset` and `centrality_score`, most
#'   central first within each cluster.
#' @keywords internal
#' @noRd
clusterCentrality <- function(snn, geneSetIds, clusterOf) {
    snn <- methods::as(snn, "CsparseMatrix")

    perCluster <- lapply(sort(unique(clusterOf)), function(clusterId) {
        clusterGenesets <- geneSetIds[clusterOf == clusterId]
        # drop = FALSE: a singleton cluster would otherwise lose its name
        subGraph <- snn[clusterGenesets, clusterGenesets, drop = FALSE]

        g <- igraph::graph_from_adjacency_matrix(
            subGraph,
            diag = FALSE,
            weighted = TRUE,
            mode = "undirected"
        )
        igraph::E(g)$distance <- 1 / igraph::E(g)$weight
        centralityScore <- igraph::betweenness(
            g, weights = igraph::E(g)$distance
        )

        # Keep the gene-set names even if the graph has no vertex names
        if (is.null(names(centralityScore))) {
            names(centralityScore) <- clusterGenesets
        }
        centralityScore <- sort(centralityScore, decreasing = TRUE)

        tibble::tibble(
            cluster = clusterId,
            geneset = names(centralityScore),
            centrality_score = unname(centralityScore)
        )
    })

    dplyr::bind_rows(perCluster)
}

#' TF-IDF of the label candidates
#'
#' Each cluster is a document and each bigram a term. Bigrams containing a
#' stop word are left out.
#'
#' @param bigrams Output of `geneSetBigrams()`.
#' @param stopWords Character vector of stop words; empty keeps every bigram.
#' @return A tibble with `cluster` (character), `label` and `tf_idf`.
#' @keywords internal
#' @noRd
labelTfIdf <- function(bigrams, stopWords) {
    stopWords <- stopWords[!is.na(stopWords) & nzchar(stopWords)]
    if (length(stopWords)) {
        # Lookarounds instead of \b, which fails next to non-word characters;
        # a hyphen counts as part of a word, so "up" does not match
        # "up-regulated"
        wordListRegex <- paste0(
            "(?<![[:alnum:]-])(?:",
            paste(stringr::str_escape(stopWords), collapse = "|"),
            ")(?![[:alnum:]-])"
        )
        hasStopWord <- grepl(
            wordListRegex, bigrams$label, ignore.case = TRUE, perl = TRUE
        )
    } else {
        hasStopWord <- rep(FALSE, nrow(bigrams))
    }

    bigrams[!hasStopWord, , drop = FALSE] %>%
        dplyr::mutate(cluster = as.character(cluster)) %>%
        dplyr::count(cluster, label, sort = TRUE) %>%
        tidytext::bind_tf_idf(label, cluster, n) %>%
        dplyr::select(cluster, label, tf_idf)
}

#' Combine the TF-IDF of a label with the centrality of its gene set
#'
#' Both scores are scaled to `[0, 1]` per cluster (centrality after
#' `log10(x + 1)`) and summed. A label found in several gene sets of a
#' cluster gets the centrality of its most central gene set.
#'
#' @param bigrams Output of `geneSetBigrams()`.
#' @param tfidf Output of `labelTfIdf()`.
#' @param centrality Output of `clusterCentrality()`.
#' @return A tibble with one row per cluster and label, with `weighted_score`.
#' @keywords internal
#' @noRd
combineLabelScores <- function(bigrams, tfidf, centrality) {
    labelGenesets <- bigrams %>%
        dplyr::mutate(cluster = as.character(cluster)) %>%
        dplyr::right_join(tfidf, by = c("label", "cluster")) %>%
        dplyr::group_by(cluster) %>%
        dplyr::mutate(tf_idf_scaled = scaleToMax(tf_idf)) %>%
        dplyr::ungroup()

    centralityScaled <- centrality %>%
        dplyr::mutate(
            centrality_score_transformed = log10(centrality_score + 1)
        ) %>%
        dplyr::group_by(cluster) %>%
        dplyr::mutate(
            centrality_score_scaled = scaleToMax(centrality_score_transformed)
        ) %>%
        dplyr::mutate(cluster = as.character(cluster)) %>%
        dplyr::ungroup()

    dplyr::inner_join(
        labelGenesets, centralityScaled, by = c("cluster", "geneset")
    ) %>%
        # remove duplicate labels within clusters
        dplyr::group_by(cluster, label, tf_idf) %>%
        dplyr::slice(which.max(centrality_score_scaled)) %>%
        dplyr::ungroup() %>%
        dplyr::mutate(
            weighted_score = tf_idf_scaled + centrality_score_scaled
        )
}

#' Scale non-negative scores to a maximum of 1
#' @keywords internal
#' @noRd
scaleToMax <- function(score) {
    m <- max(score, na.rm = TRUE)
    if (m > 0) score / m else 0
}

#' Highest-scoring rows of each cluster
#'
#' @param table A table with a `cluster` column.
#' @param scoreColumn Name of the score column.
#' @param n Number of rows to keep per cluster.
#' @return The top `n` rows per cluster, with a numeric `cluster`.
#' @keywords internal
#' @noRd
topPerCluster <- function(table, scoreColumn, n) {
    table %>%
        dplyr::mutate(cluster = as.numeric(cluster)) %>%
        dplyr::group_by(cluster) %>%
        dplyr::slice_max(.data[[scoreColumn]], n = n, with_ties = FALSE) %>%
        dplyr::ungroup()
}

#' Make the top label of every cluster unique
#'
#' Clusters sharing a top label get their second label appended, then their
#' id if still not unique.
#'
#' @param labelsDefault Table with `label`, `cluster` and `weighted_score`.
#' @return The table with unique top labels.
#' @keywords internal
#' @noRd
deduplicateLabels <- function(labelsDefault) {
    labelsDefault <- labelsDefault %>%
        dplyr::group_by(cluster) %>%
        dplyr::arrange(dplyr::desc(weighted_score), .by_group = TRUE) %>%
        dplyr::mutate(rank = dplyr::row_number()) %>%
        dplyr::ungroup()

    sharedTop <- sharedTopLabels(labelsDefault)
    if (length(sharedTop)) {
        secondLabel <- labelsDefault %>%
            dplyr::filter(rank == 2) %>%
            dplyr::select(cluster, second_label = label)

        labelsDefault <- labelsDefault %>%
            dplyr::left_join(secondLabel, by = "cluster") %>%
            dplyr::mutate(
                label = ifelse(
                    rank == 1 & label %in% sharedTop & !is.na(second_label),
                    paste0(label, "; ", second_label),
                    label
                )
            ) %>%
            dplyr::select(-second_label)
    }

    stillShared <- sharedTopLabels(labelsDefault)
    if (length(stillShared)) {
        labelsDefault <- labelsDefault %>%
            dplyr::mutate(
                label = ifelse(
                    rank == 1 & label %in% stillShared,
                    paste0(label, " (", cluster, ")"),
                    label
                )
            )
    }

    labelsDefault %>%
        dplyr::select(label, cluster, weighted_score)
}

#' Top labels used by more than one cluster
#' @keywords internal
#' @noRd
sharedTopLabels <- function(labelsDefault) {
    topLabels <- labelsDefault$label[labelsDefault$rank == 1]
    unique(topLabels[duplicated(topLabels)])
}

#' Whether gene-set names look like database ids
#'
#' A name looks like an id if it matches a known id format (GO, Reactome,
#' KEGG, WikiPathways, MSigDB systematic names, HPO, MPO, DOID), or if it has
#' no word of three or more letters without digits.
#'
#' @param x Character vector of gene-set names or label texts.
#' @return A logical vector.
#' @keywords internal
#' @noRd
looksLikeId <- function(x) {
    knownId <- grepl(
        paste0(
            "^(GO|HP|MP|DOID):[0-9]+$|^R-[A-Z]{3}-[0-9]+$|",
            "^(hsa|mmu|rno|map|ko)[0-9]{5}$|^WP[0-9]+$|^M[0-9]+$"
        ),
        x
    )
    tokens <- strsplit(x, "[^[:alnum:]]+")
    noWord <- vapply(tokens, function(token) {
        !any(grepl("^[[:alpha:]]{3,}$", token))
    }, logical(1))

    knownId | noWord
}
