#' Cluster gene sets
#'
#' @param x 'gsList' object created with the 'initializeList()'
#'   function.
#' @param resolution Vector with the desired clustering resolutions to use.
#'   Higher number usually results in more clusters.
#' @param K Integer or NA. Number of nearest neighbors used when building the
#'   KNN graph. If `NA` (default) it is set to `round(sqrt(N))`, where `N` is
#'   the number of gene sets. Must be smaller than `N`.
#' @param verbose a logic indicating whether to print progress statements.
#'   Defaults to TRUE.
#'
#' @details More than 50 gene sets are needed. The steps are:
#'   \enumerate{
#'     \item The gene x gene-set membership matrix is weighted by term
#'       frequency-inverse document frequency (TF-IDF; the first method of
#'       `Signac::RunTFIDF()`) and reduced by latent semantic indexing (LSI,
#'       a truncated SVD) to up to 50 dimensions (fewer when there are fewer
#'       genes). The first dimension, which mostly reflects gene-set size, is
#'       left out, and the dimensions up to the elbow of the scree curve are
#'       used.
#'     \item A K-nearest-neighbor graph with the cosine distance, and from it
#'       a shared nearest neighbor (SNN) graph, are built on these dimensions
#'       (`Seurat::FindNeighbors()`); see [getSNN()] to get the graph.
#'     \item The SNN graph is clustered with the Louvain algorithm
#'       (`Seurat::FindClusters()`) at each resolution.
#'     \item The resolution with the highest silhouette score is selected as
#'       the default (see below). The UMAP of the LSI dimensions is computed
#'       for plotting.
#'   }
#'
#'   **How the defaults were chosen.** The defaults come from a grid search
#'   on 101 enrichment results (MSigDB C5 gene sets) of public RNA-seq
#'   comparisons, taken from the 100 studies (199 comparisons) collected by
#'   Dam et al. (2023, \doi{10.1186/s12915-023-01724-w}). The grid compared
#'   whether to drop the first LSI dimension, the number of neighbors K, the
#'   TF-IDF variant, the distance metric for the nearest-neighbor search and
#'   the clustering algorithm. The combination kept was the one with the
#'   highest median, over the 101 results, of the best silhouette score
#'   across the resolution grid. The grid search used one gene-set
#'   collection, so the defaults may not be the best for others, and the
#'   silhouette score measures how well the clusters are separated, not
#'   whether they are biologically meaningful.
#'
#'   **Choosing the resolution.** The selected resolution is a starting
#'   point, not the answer. The silhouette score measures how well the
#'   clusters are separated in the SNN graph, not whether they are
#'   biologically meaningful, and the scores of different resolutions are
#'   often close. We recommend choosing the resolution with the cluster tree
#'   of [plotClustree()], which shows how clusters split as the resolution
#'   grows, and setting it with [updateResolution()].
#'
#'   **Silhouette score.** The silhouette width of a gene set compares its
#'   mean distance to the other gene sets of its cluster with its mean distance
#'   to the closest other cluster, using the distance `1 - SNN`. The score of a
#'   resolution is the mean of the per-cluster average widths, so that every
#'   cluster counts equally: with the mean over all gene sets, a resolution
#'   can score high only because it separates a few large clusters well, while
#'   the small clusters, which hold the specific themes, are poorly separated.
#'   Both scores are stored; see [getResolutions()] and [silhouetteScores()].
#'   They are computed exactly from the sparse SNN graph.
#'
#'   **Edge of the grid.** If the selected resolution is the lowest or the
#'   highest one tested, a warning suggests extending `resolution`, since a
#'   resolution outside the tested range may score higher.
#'
#'   **Input order.** The gene sets and genes are sorted by name in
#'   [initializeList()], so the clusters do not depend on the order of the
#'   input.
#'
#'   Clustering does not change the random number stream of the R session:
#'   the UMAP restores it afterwards.
#'   Re-clustering an object removes its existing labels, so run
#'   `labelClusters()` again afterwards.
#'
#' @return 'gsList' object with clustering stored. The resolution with the
#'  highest silhouette score is the active resolution, used by the plotting
#'  and table functions unless another one is given or set with
#'  [updateResolution()].
#' @seealso [plotClustree()], [updateResolution()], [getResolutions()],
#'   [silhouetteScores()], [getEmbedding()], [getSNN()]
#' @export
#'
#' @examples
#' data(exampleGeneSets, exampleEnrichment)
#' gsListObject <- initializeList(
#'     geneSets = exampleGeneSets,
#'     geneSetsDF = exampleEnrichment,
#'     verbose = FALSE
#' )
#' gsListObject <- clusterGeneSets(
#'     gsListObject,
#'     resolution = c(0.6, 1.1),
#'     verbose = FALSE
#' )
clusterGeneSets <-
    function(
        x,
        resolution = c(0.1, 0.3, 0.6, 1.1, 1.6, 2.1, 2.6, 3.1, 4.1, 5.1),
        K = NA,
        verbose = TRUE
        ) {

        resolution <- checkClusterInput(x, resolution, K)
        nGeneSets <- ncol(x@membership)
        selectedK <- if (is.na(K)) round(sqrt(nGeneSets)) else as.integer(K)

        if(verbose) {
            message("Clustering gene sets...")
        }

        graphResult <- buildGeneSetGraph(x@membership, selectedK, verbose)
        seuratObj <- graphResult$seurat

        clusterResult <- clusterResolutions(seuratObj, resolution, verbose)
        seuratObj <- clusterResult$seurat
        resolutionsTested <- clusterResult$resolutions

        silhouettes <- resolutionSilhouettes(seuratObj, resolutionsTested)
        bestRes <- selectResolution(resolutionsTested, silhouettes$cluster)

        Seurat::Idents(seuratObj) <-
            seuratObj@meta.data[[resolutionColumnName(bestRes)]]
        seuratObj@meta.data$best_cluster_res <- resolutionColumnName(bestRes)
        seuratObj <- Seurat::AddMetaData(
            seuratObj, colnames(seuratObj), col.name = "gene_set"
        )

        # Labels of an earlier clustering no longer match the new clusters
        x@cluster <- seuratObj
        x@labels <- list()

        resolutionNames <- as.character(resolutionsTested)
        x@metadata$k <- selectedK
        x@metadata$lsi_elbow_cutoff <- graphResult$elbowCutoff
        x@metadata$resolutions_tested <- resolutionsTested
        x@metadata$n_clusters <- stats::setNames(
            clusterResult$nClusters, resolutionNames
        )
        x@metadata$selected_resolution <- bestRes
        x@metadata$active_resolution <- resolutionColumnName(bestRes)
        x@metadata$silhouette_scores <- stats::setNames(
            silhouettes$cluster, resolutionNames
        )
        x@metadata$silhouette_scores_genesets <- stats::setNames(
            silhouettes$geneSet, resolutionNames
        )
        x@metadata$clustered_at <- Sys.time()
        methods::validObject(x)

        if(verbose) {
            message(paste0(
                clusterResult$nClusters, " clusters found for resolution ",
                resolutionsTested, collapse = "\n"
            ))
            message(
                "Resolution ", bestRes, " has the highest silhouette score ",
                "and is set as default. Choose the resolution with ",
                "plotClustree() and updateResolution()."
            )
            message("Clustering DONE")
        }

        return(x)
    }

#' Check the input of clusterGeneSets()
#'
#' @return The unique resolutions.
#' @keywords internal
#' @noRd
checkClusterInput <- function(x, resolution, K) {
    if (!inherits(x, "gsList")) {
        stop("'x' should be a gsList object.")
    }

    if (!is.numeric(resolution) || !length(resolution) ||
        anyNA(resolution) || any(!is.finite(resolution)) ||
        any(resolution <= 0)) {
        stop("'resolution' should be a vector of positive numbers.")
    }

    nGeneSets <- ncol(x@membership)
    if (nGeneSets <= 50) {
        stop(
            "More than 50 gene sets are needed for clustering; got ",
            nGeneSets, "."
        )
    }

    if (length(K) != 1L) {
        stop("'K' should be NA or a single whole number.")
    }
    if (!is.na(K)) {
        if (!is.numeric(K) || K != round(K) || K < 2 || K >= nGeneSets) {
            stop(
                "'K' should be NA or a whole number between 2 and the ",
                "number of gene sets minus 1 (", nGeneSets - 1, ")."
            )
        }
    }

    unique(resolution)
}

#' LSI embedding, UMAP and SNN graph of the gene sets
#'
#' @param membership Sparse genes x gene-sets matrix.
#' @param k Number of nearest neighbors.
#' @param verbose Logical.
#' @return A list with the Seurat object (`seurat`), holding the LSI and UMAP
#'   reductions and the SNN graph, and the LSI elbow (`elbowCutoff`).
#' @keywords internal
#' @noRd
buildGeneSetGraph <- function(membership, k, verbose = TRUE) {
    # Seurat replaces underscores in feature (gene) names and warns; the
    # gene names of the Seurat object are not used, so that warning is muffled
    seuratObj <- withCallingHandlers(
        Seurat::CreateSeuratObject(counts = membership, assay = "GSEA"),
        warning = function(w) {
            if (grepl("underscores", conditionMessage(w), fixed = TRUE)) {
                invokeRestart("muffleWarning")
            }
        }
    )

    # TF-IDF + truncated SVD
    seuratObj <- runLSI(seuratObj, verbose = verbose)
    elbowCutoff <- kvsElbow(variance = seuratObj@reductions$lsi@stdev)$
        elbow_cutoff

    # RunUMAP() reseeds the global RNG; keep the user's random numbers.
    # The option turns off the notice that older Seurat 5 releases give
    # about the default UMAP method; newer releases do not give it.
    seuratObj <- withr::with_preserve_seed(
        withr::with_options(
            list(Seurat.warn.umap.uwot = FALSE),
            Seurat::RunUMAP(
                seuratObj,
                reduction = "lsi",
                dims = 2:elbowCutoff,
                verbose = FALSE
            )
        )
    )

    if (verbose) {
        message("Using K = ", k, " nearest neighbors.")
    }

    seuratObj <- Seurat::FindNeighbors(
        object = seuratObj,
        reduction = 'lsi',
        dims = 2:elbowCutoff,
        annoy.metric = "cosine",
        k.param = k,
        compute.SNN = TRUE,
        verbose = FALSE
    )

    list(seurat = seuratObj, elbowCutoff = elbowCutoff)
}

#' Louvain clustering of the SNN graph at several resolutions
#'
#' One resolution at a time, so a failing one (e.g. a very high one) is
#' skipped.
#'
#' @return A list with the Seurat object with one `GSEA_snn_res.<res>`
#'   metadata column per resolution (`seurat`), the resolutions that worked
#'   (`resolutions`) and their numbers of clusters (`nClusters`).
#' @keywords internal
#' @noRd
clusterResolutions <- function(seuratObj, resolution, verbose = TRUE) {
    snnGraph <- seuratObj@graphs$GSEA_snn

    resolutionsTested <- numeric(0)
    nClusters <- integer(0)
    failures <- character(0)
    for (localRes in resolution) {
        clusters <- tryCatch(
            withCallingHandlers(
                Seurat::FindClusters(
                    object = snnGraph,
                    resolution = localRes,
                    algorithm = 1,
                    verbose = verbose
                ),
                # Seurat warns this just before it fails at very high
                # resolutions; the error is reported below
                warning = function(w) {
                    if (grepl("no non-missing arguments to max",
                        conditionMessage(w), fixed = TRUE)) {
                        invokeRestart("muffleWarning")
                    }
                }
            ),
            error = function(e) e
        )

        if (inherits(clusters, "error")) {
            failures[as.character(localRes)] <- conditionMessage(clusters)
            if (verbose) {
                message(
                    "Resolution ", localRes, " failed (",
                    conditionMessage(clusters), ") - skipping."
                )
            }
            next
        }

        # Ids start at 0 with numeric level order
        clusterFactor <- numericClusterFactor(clusters[colnames(snnGraph), 1])
        seuratObj@meta.data[[resolutionColumnName(localRes)]] <- clusterFactor

        resolutionsTested <- c(resolutionsTested, localRes)
        nClusters <- c(nClusters, nlevels(clusterFactor))
    }

    if (!length(resolutionsTested)) {
        failureLines <- paste0(
            "  resolution ", names(failures), ": ", failures,
            collapse = "\n"
        )
        stop("Clustering failed for every resolution:\n", failureLines)
    }

    list(
        seurat = seuratObj,
        resolutions = resolutionsTested,
        nClusters = nClusters
    )
}

#' Silhouette scores of every clustered resolution
#'
#' @return A list with the per-cluster mean (`cluster`) and the mean over gene
#'   sets (`geneSet`) of the silhouette widths, one value per resolution.
#' @keywords internal
#' @noRd
resolutionSilhouettes <- function(seuratObj, resolutions) {
    snn <- seuratObj@graphs$GSEA_snn
    scores <- vapply(resolutions, function(localRes) {
        clusters <- seuratObj@meta.data[[resolutionColumnName(localRes)]]
        silhouetteScore(clusters[match(colnames(snn), colnames(seuratObj))],
            snn)
    }, numeric(2))

    list(cluster = scores[1, ], geneSet = scores[2, ])
}

#' Choose the resolution with the highest silhouette score
#'
#' Warns when the best resolution is the lowest or highest one tested, since a
#' resolution outside the tested range may then score higher.
#'
#' @param resolutions Resolutions that were clustered.
#' @param scores Their silhouette scores; `NA` is never chosen.
#' @return The selected resolution.
#' @keywords internal
#' @noRd
selectResolution <- function(resolutions, scores) {
    if (all(is.na(scores))) {
        warning(
            "The silhouette score could not be computed for any ",
            "resolution; using resolution ", resolutions[1], " as default.",
            call. = FALSE
        )
        return(resolutions[1])
    }

    bestRes <- resolutions[which.max(scores)]

    if (length(resolutions) > 1) {
        if (bestRes == min(resolutions)) {
            warning(
                "The selected resolution (", bestRes, ") is the lowest one ",
                "tested, so a lower resolution may have a higher silhouette ",
                "score. Consider adding lower resolutions, e.g. 'resolution = ",
                "c(", signif(bestRes / 4, 2), ", ", signif(bestRes / 2, 2),
                ", ", bestRes, ", ...)'.",
                call. = FALSE
            )
        } else if (bestRes == max(resolutions)) {
            warning(
                "The selected resolution (", bestRes, ") is the highest one ",
                "tested, so a higher resolution may have a higher silhouette ",
                "score. Consider adding higher resolutions, e.g. ",
                "'resolution = c(..., ", bestRes, ", ",
                signif(bestRes * 1.5, 2), ", ", signif(bestRes * 2, 2), ")'.",
                call. = FALSE
            )
        }
    }

    bestRes
}

#' Silhouette widths of a clustering of the SNN graph
#'
#' Exact silhouette widths with the distance `1 - SNN`, computed from the
#' sparse graph: the mean distance of a gene set to a cluster only needs the
#' sum of its SNN similarities to the members of that cluster, so no dense
#' N x N matrix is made. Gives the same widths as
#' `cluster::silhouette(clusters, dmatrix = as.matrix(1 - snn))`: a gene set
#' alone in its cluster has width 0.
#'
#' @param clusters Cluster of each gene set, in the order of the graph.
#' @param snn The SNN graph (sparse, symmetric, values in `[0, 1]`).
#' @return The silhouette width of each gene set.
#' @keywords internal
#' @noRd
silhouetteWidths <- function(clusters, snn) {
    clusters <- as.integer(factor(clusters))
    n <- length(clusters)
    k <- max(clusters)
    sizes <- tabulate(clusters, k)

    indicator <- Matrix::sparseMatrix(
        i = seq_len(n), j = clusters, x = 1, dims = c(n, k)
    )
    # Sum of the similarities of each gene set to the members of each cluster
    clusterSims <- methods::as(
        methods::as(snn, "CsparseMatrix") %*% indicator, "TsparseMatrix"
    )
    rows <- clusterSims@i + 1L
    cols <- clusterSims@j + 1L
    sums <- clusterSims@x
    isOwn <- cols == clusters[rows]

    # a: mean distance to the other members of the own cluster
    ownSum <- numeric(n)
    ownSum[rows[isOwn]] <- sums[isOwn]
    ownSize <- sizes[clusters]
    a <- 1 - (ownSum - unname(Matrix::diag(snn))) / (ownSize - 1)

    # b: smallest mean distance to another cluster; a cluster without any
    # SNN link is at distance 1
    otherRows <- rows[!isOwn]
    otherDist <- 1 - sums[!isOwn] / sizes[cols[!isOwn]]
    b <- rep(Inf, n)
    if (length(otherDist)) {
        minDist <- tapply(otherDist, otherRows, min)
        b[as.integer(names(minDist))] <- minDist
    }
    nLinked <- tabulate(otherRows, n)
    b[nLinked < k - 1] <- pmin(b[nLinked < k - 1], 1)

    widths <- (b - a) / pmax(a, b)
    widths[ownSize == 1 | pmax(a, b) == 0] <- 0
    widths
}

#' Silhouette scores of a clustering
#'
#' Internal helper for `clusterGeneSets()`.
#'
#' @param clusters Cluster of each gene set, in the order of the graph.
#' @param snn The SNN graph.
#' @return A numeric vector of length 2: the mean of the per-cluster average
#'   silhouette widths (used to choose the resolution) and the mean over all
#'   gene sets. Both are 0 for a single cluster and `NA` when the silhouette
#'   is not defined (every gene set in its own cluster).
#' @keywords internal
#' @noRd
silhouetteScore <- function(clusters, snn) {
    nClusters <- length(unique(clusters))
    if (nClusters == 1) {
        return(c(0, 0))
    }
    if (nClusters >= length(clusters)) {
        return(c(NA_real_, NA_real_))
    }

    widths <- silhouetteWidths(clusters, snn)
    clusterMeans <- tapply(widths, as.integer(factor(clusters)), mean)
    c(mean(clusterMeans), mean(widths))
}
