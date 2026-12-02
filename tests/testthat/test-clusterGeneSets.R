test_that("the workflow reproduces the shipped example object", {
    g <- withoutEdgeWarning(geneSetSimplifyR(
        exampleGeneSets, exampleEnrichment,
        removeFirstWord = TRUE, verbose = FALSE
    ))
    # Resolutions above 1 split a few gene sets differently with older
    # dependencies (e.g. Seurat 5.0.0, igraph 2.1.1, irlba 2.3.5.1)
    resCols <- grep("^GSEA_snn_res[.]0[.]",
        names(exampleGsList@cluster@meta.data),
        value = TRUE
    )
    expect_equal(
        g@cluster@meta.data[, resCols],
        exampleGsList@cluster@meta.data[, resCols]
    )
    expect_equal(extractResolution(g), extractResolution(exampleGsList))
    expect_equal(
        levels(g@cluster@active.ident),
        levels(exampleGsList@cluster@active.ident)
    )
})

test_that("50 or fewer gene sets give a clear error", {
    input <- smallInput(50)
    g <- initializeList(input$sets, input$df, verbose = FALSE)
    expect_error(clusterGeneSets(g, verbose = FALSE), "More than 50 gene sets")
})

test_that("arguments are validated", {
    input <- smallInput()
    g <- initializeList(input$sets, input$df, verbose = FALSE)
    expect_error(clusterGeneSets(g, K = 1, verbose = FALSE), "'K'")
    expect_error(clusterGeneSets(g, K = 60, verbose = FALSE), "'K'")
    expect_error(clusterGeneSets(g, K = NULL, verbose = FALSE), "'K'")
    expect_error(
        clusterGeneSets(g, resolution = -1, verbose = FALSE), "positive"
    )
})

test_that("clustering does not change the session's random numbers", {
    input <- smallInput()
    g <- initializeList(input$sets, input$df, verbose = FALSE)
    set.seed(1)
    expected <- stats::runif(3)
    set.seed(1)
    invisible(clusterGeneSets(g, resolution = 1, verbose = FALSE))
    expect_equal(stats::runif(3), expected)
})

test_that("an error lists why every resolution failed", {
    input <- smallInput()
    g <- initializeList(input$sets, input$df, verbose = FALSE)
    local_mocked_bindings(
        FindClusters = function(...) stop("clustering exploded"),
        .package = "Seurat"
    )
    expect_error(
        clusterGeneSets(g, resolution = c(1, 2), verbose = FALSE),
        "resolution 1: clustering exploded"
    )
})

test_that("re-clustering removes stale labels", {
    input <- smallInput()
    g <- initializeList(input$sets, input$df, verbose = FALSE)
    g <- labelClusters(clusterGeneSets(g, resolution = 1, verbose = FALSE),
        verbose = FALSE)
    expect_true(length(g@labels) > 0)
    g <- clusterGeneSets(g, resolution = 2, verbose = FALSE)
    expect_length(g@labels, 0)
})

test_that("the silhouette score handles degenerate clusterings", {
    d <- as.matrix(stats::dist(matrix(c(1, 2, 10, 11, 20), ncol = 1)))
    snn <- Matrix::Matrix(1 - d / max(d), sparse = TRUE)
    expect_equal(silhouetteScore(c(0, 0, 0, 0, 0), snn), c(0, 0))
    expect_true(all(is.na(silhouetteScore(0:4, snn))))
    expect_true(all(silhouetteScore(c(0, 0, 1, 1, 2), snn) > 0))
})

test_that("the sparse silhouette equals cluster::silhouette()", {
    skip_if_not_installed("cluster")
    snn <- getSNN(exampleGsList)
    d <- as.matrix(1 - snn)
    set.seed(1)
    clusterings <- c(
        lapply(availableResolutionColumns(exampleGsList), function(column) {
            exampleGsList@cluster@meta.data[colnames(snn), column]
        }),
        # random clusterings, some with singletons
        lapply(c(2, 30, 120), sample, size = ncol(snn), replace = TRUE)
    )
    for (clusters in clusterings) {
        clusterIds <- as.integer(factor(clusters))
        sil <- cluster::silhouette(clusterIds, dmatrix = d)
        expect_equal(
            silhouetteWidths(clusters, snn),
            unname(sil[, "sil_width"])
        )
        expect_equal(
            silhouetteScore(clusters, snn),
            c(mean(summary(sil)$clus.avg.widths), mean(sil[, "sil_width"]))
        )
    }
})

test_that("a selected resolution at the edge of the grid gives a warning", {
    expect_warning(
        expect_equal(selectResolution(c(0.5, 1, 2), c(0.4, 0.3, 0.2)), 0.5),
        "lowest one tested"
    )
    expect_warning(
        expect_equal(selectResolution(c(0.5, 1, 2), c(0.2, 0.3, 0.4)), 2),
        "highest one tested"
    )
    expect_no_warning(
        expect_equal(selectResolution(c(0.5, 1, 2), c(0.2, 0.4, 0.3)), 1)
    )
    expect_no_warning(selectResolution(1, 0.3))
    expect_warning(
        expect_equal(selectResolution(c(1, 2), c(NA, NA)), 1),
        "could not be computed"
    )
})

test_that("the elbow works on short and flat scree curves", {
    expect_equal(kvsElbow(c(5, 4, 3))$elbow_cutoff, 3)
    expect_gte(kvsElbow(c(10, 5, 3, 2.5, 2.4, 2.3, 2.2))$elbow_cutoff, 2)
    expect_equal(kvsElbow(c(10, rep(1, 10)))$elbow_cutoff, 11)
    expect_error(kvsElbow(c(1, 2, 3)), "decreasing")
})

test_that("fewer genes than gene sets can be clustered", {
    set.seed(3)
    genes <- paste0("G", 1:12)
    sets <- lapply(1:60, function(i) sample(genes, sample(3:6, 1)))
    names(sets) <- paste0("SET_", 1:60)
    g <- initializeList(sets, verbose = FALSE)
    expect_s4_class(
        clusterGeneSets(g, resolution = 1, verbose = FALSE), "gsList"
    )
})

test_that("the truncated SVD does not change the session's random numbers", {
    A <- matrix(stats::runif(200 * 150), 200)
    set.seed(1)
    expected <- stats::runif(3)
    set.seed(1)
    invisible(truncatedSVD(A, n = 10, verbose = FALSE))
    expect_equal(stats::runif(3), expected)
})

test_that("the clusters do not depend on the input order", {
    set.seed(7)
    shuffledSets <- exampleGeneSets[sample(length(exampleGeneSets))]
    shuffledSets <- lapply(shuffledSets, sample)
    shuffledDF <- exampleEnrichment[sample(nrow(exampleEnrichment)), ]

    g1 <- withoutEdgeWarning(clusterGeneSets(
        initializeList(exampleGeneSets, exampleEnrichment, verbose = FALSE),
        verbose = FALSE
    ))
    g2 <- withoutEdgeWarning(clusterGeneSets(
        initializeList(shuffledSets, shuffledDF, verbose = FALSE),
        verbose = FALSE
    ))

    expect_identical(g1@membership, g2@membership)
    expect_identical(g1@enrichmentScore, g2@enrichmentScore)
    resCols <- availableResolutionColumns(g1)
    expect_identical(
        g1@cluster@meta.data[, resCols],
        g2@cluster@meta.data[, resCols]
    )
})

test_that("planted modules are recovered", {
    # 10 modules of 20 gene sets; at resolution 0.1 two modules merge, as
    # expected for so few gene sets
    planted <- plantedModules()
    g <- withoutEdgeWarning(clusterGeneSets(
        initializeList(planted$sets, planted$df, verbose = FALSE),
        resolution = c(0.3, 0.6, 1.1, 2.1, 3.1, 5.1),
        verbose = FALSE
    ))
    module <- planted$df$module[match(colnames(g@cluster), planted$df$pathway)]
    for (column in availableResolutionColumns(g)) {
        clusters <- g@cluster@meta.data[[column]]
        contingency <- table(clusters, module) > 0
        # one module per cluster and one cluster per module
        expect_true(all(rowSums(contingency) == 1), info = column)
        expect_true(all(colSums(contingency) == 1), info = column)
    }
})
