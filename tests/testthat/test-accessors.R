test_that("getResolutions() lists every resolution with its scores", {
    res <- getResolutions(exampleGsList)
    tested <- exampleGsList@metadata$resolutions_tested
    expect_equal(res$resolution, tested)
    expect_equal(
        res$nClusters,
        vapply(availableResolutionColumns(exampleGsList), function(column) {
            nlevels(exampleGsList@cluster@meta.data[[column]])
        }, integer(1), USE.NAMES = FALSE)
    )
    expect_equal(sum(res$best), 1)
    expect_equal(res$resolution[res$best], tested[which.max(res$silhouette)])
    expect_equal(res$resolution[res$active], extractResolution(exampleGsList))

    moved <- updateResolution(exampleGsList, 0.6)
    expect_equal(getResolutions(moved)$resolution[getResolutions(moved)$active],
        0.6)
})

test_that("silhouetteScores() returns both definitions", {
    clusterScores <- silhouetteScores(exampleGsList)
    expect_named(clusterScores,
        as.character(exampleGsList@metadata$resolutions_tested))
    expect_equal(unname(clusterScores), getResolutions(exampleGsList)$silhouette)
    expect_equal(
        unname(silhouetteScores(exampleGsList, "geneSet")),
        getResolutions(exampleGsList)$silhouetteGeneSets
    )
    expect_error(silhouetteScores(exampleGsList, "other"))
})

test_that("getEmbedding() returns the UMAP and the LSI dimensions used", {
    umap <- getEmbedding(exampleGsList)
    expect_equal(dim(umap), c(196L, 2L))
    expect_equal(rownames(umap), colnames(getMembership(exampleGsList)))
    lsi <- getEmbedding(exampleGsList, "lsi")
    expect_equal(ncol(lsi), exampleGsList@metadata$lsi_elbow_cutoff - 1)
    expect_equal(colnames(lsi)[1], "LSI_2")
})

test_that("accessors need a clustered gsList", {
    g <- initializeList(exampleGeneSets[1:60], verbose = FALSE)
    expect_s4_class(getMembership(g), "dgCMatrix")
    expect_error(getResolutions(g), "No clustering")
    expect_error(getEmbedding(g), "No clustering")
    expect_error(getMembership(list()), "gsList")
})

test_that("show() lists the tested resolutions", {
    expect_output(show(exampleGsList), "resolutions tested \\(clusters\\): 0.1 \\(")
})

test_that("the membership matrix is sparse and matches the gene sets", {
    m <- getMembership(exampleGsList)
    expect_s4_class(m, "dgCMatrix")
    expect_equal(colnames(m), sort(names(exampleGeneSets), method = "radix"))
    expect_equal(
        unname(Matrix::colSums(m)),
        unname(lengths(exampleGeneSets)[colnames(m)])
    )
    oneSet <- colnames(m)[1]
    expect_setequal(rownames(m)[m[, oneSet] != 0], exampleGeneSets[[oneSet]])
})

test_that("invalid gsList objects are rejected", {
    g <- exampleGsList
    g@enrichmentScore <- g@enrichmentScore[-1, ]
    g@enrichmentScore <- g@enrichmentScore[
        g@enrichmentScore$pathway != g@enrichmentScore$pathway[1], ]
    expect_error(validObject(g), "same\\s+gene sets")

    g <- exampleGsList
    g@membership <- g@membership[, rev(colnames(g@membership))]
    expect_error(validObject(g), "'cluster' should hold")

    expect_error(
        methods::new("gsList", cluster = "not a Seurat object"),
        "SeuratOrNULL"
    )
    expect_true(validObject(exampleGsList))
})
