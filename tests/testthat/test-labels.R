test_that("TF-IDF of the label candidates matches a hand computation", {
    bigrams <- tibble::tibble(
        geneset = c("A", "B", "B", "C", "D", "D"),
        label = c(
            "Dna Replication", "Dna Replication", "Replication Fork",
            "Immune Response", "Dna Replication", "Replication Stress"
        ),
        cluster = c(0, 0, 0, 1, 1, 1)
    )
    tfidf <- labelTfIdf(bigrams, stopWords = character(0))
    value <- function(clusterId, label) {
        tfidf$tf_idf[tfidf$cluster == clusterId & tfidf$label == label]
    }
    # "Dna Replication" is in both clusters: idf = log(2 / 2) = 0
    expect_equal(value("0", "Dna Replication"), 0)
    # tf = 1 / 3 in each cluster, idf = log(2 / 1)
    expect_equal(value("0", "Replication Fork"), log(2) / 3)
    expect_equal(value("1", "Immune Response"), log(2) / 3)

    # Stop words remove whole bigrams
    noFork <- labelTfIdf(bigrams, stopWords = "fork")
    expect_false("Replication Fork" %in% noFork$label)
})

test_that("bigrams keep hyphenated words and ignore case", {
    bigrams <- geneSetBigrams(
        geneSetIds = c("S1", "S2", "S3", "S4"),
        texts = c(
            "N-linked glycosylation", "DNA Replication", "DNA replication",
            "Interleukin-1_signaling"
        ),
        clusterOf = c(0, 0, 0, 1),
        removeFirstWord = FALSE
    )
    expect_equal(
        bigrams$label,
        c("N-linked Glycosylation", "Dna Replication", "Dna Replication",
            "Interleukin-1 Signaling")
    )
    expect_equal(sum(bigrams$label == "Dna Replication"), 2)

    # removeFirstWord applies to the text the labels are made from
    stripped <- geneSetBigrams(
        "S1", "GOBP_DNA_REPLICATION", 0, removeFirstWord = TRUE
    )
    expect_equal(stripped$label, "Dna Replication")
})

test_that("stop words do not match inside hyphenated words", {
    bigrams <- tibble::tibble(
        geneset = c("A", "B"),
        label = c("Up-regulated Genes", "Genes Up"),
        cluster = c(0, 1)
    )
    tfidf <- labelTfIdf(bigrams, stopWords = "up")
    expect_equal(tfidf$label, "Up-regulated Genes")
})

test_that("gene-set ids are recognized", {
    expect_true(all(looksLikeId(c(
        "GO:0006260", "R-HSA-69306", "hsa03030", "WP466", "M5890",
        "HP:0000118", "DOID:162", "ABC123_45"
    ))))
    expect_false(any(looksLikeId(c(
        "REACTOME_DNA_REPLICATION", "HALLMARK_P53_PATHWAY",
        "SCHLOSSER_SERUM_RESPONSE_DN", "DNA replication", "GOBP_CELL_CYCLE"
    ))))
})

test_that("descriptions are used for labels and ids give a warning", {
    planted <- plantedModules()

    withIds <- withoutEdgeWarning(clusterGeneSets(
        initializeList(planted$sets, planted$df[, c("pathway",
            "enrichment_score")], verbose = FALSE),
        resolution = 1.1, verbose = FALSE
    ))
    expect_warning(
        labelClusters(withIds, verbose = FALSE),
        "look like ids"
    )

    g <- withoutEdgeWarning(geneSetSimplifyR(
        planted$sets, planted$df, resolution = 1.1, verbose = FALSE
    ))
    table <- extractTable(g, summarize = FALSE)
    expect_true("description" %in% colnames(table))

    # Every cluster is one module, labeled with its theme
    module <- planted$df$module[match(table$pathway, planted$df$pathway)]
    expect_true(all(tapply(module, table$cluster, dplyr::n_distinct) == 1))
    themeOf <- tapply(module, table$cluster, unique)
    expect_equal(
        tolower(names(themeOf)),
        tolower(planted$themes[unlist(themeOf)])
    )

    # The label panels show descriptions instead of ids
    p <- plotClusterLabels(g, clusterNumber = 0)
    expect_false(any(grepl("^GO:", as.character(p$data$label))))
})

test_that("descriptions are checked", {
    input <- smallInput(20)
    df <- input$df

    df$description <- "https://www.gsea-msigdb.org/gsea/msigdb/cards/X"
    expect_error(
        initializeList(input$sets, df, verbose = FALSE),
        "not links"
    )

    df$description <- paste(rep("word", 30), collapse = " ")
    expect_warning(
        initializeList(input$sets, df, verbose = FALSE),
        "long"
    )

    twoSources <- df[rep(1, 2), ]
    twoSources$source <- c("a", "b")
    twoSources$description <- c("one name", "another name")
    expect_error(
        initializeList(input$sets, twoSources, verbose = FALSE),
        "one description"
    )

    # Missing descriptions fall back to the gene-set name
    df$description <- NA
    df$description[1] <- "my term"
    g <- initializeList(input$sets, df, verbose = FALSE)
    texts <- geneSetLabelText(g)
    expect_equal(unname(texts[df$pathway[1]]), "my term")
    expect_equal(unname(texts[df$pathway[2]]), df$pathway[2])
})

test_that("a GeneSetCollection is accepted", {
    skip_if_not_installed("GSEABase")
    sets <- exampleGeneSets[1:20]
    collection <- GSEABase::GeneSetCollection(lapply(names(sets), function(n) {
        GSEABase::GeneSet(sets[[n]], setName = n)
    }))
    fromCollection <- initializeList(collection, verbose = FALSE)
    fromList <- initializeList(sets, verbose = FALSE)
    expect_identical(fromCollection@membership, fromList@membership)
})
