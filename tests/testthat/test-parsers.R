test_that("parseFgsea keeps significant pathways and p-values", {
    pathways <- names(exampleGeneSets)[1:30]
    res <- data.frame(
        pathway = c(pathways, "NOT_IN_SETS"),
        pval = c(rep(c(0.001, 0.5), 15), 0.001),
        padj = c(rep(c(0.01, 0.6), 15), 0.01),
        NES = seq(-2, 2, length.out = 31)
    )
    expect_warning(
        parsed <- parseFgsea(res, exampleGeneSets, cutoff = 0.05, source = "A"),
        "not in 'geneSets'"
    )
    expect_equal(nrow(parsed$geneSetsDF), 15)
    expect_true(all(c("pval", "padj") %in% names(parsed$geneSetsDF)))
    expect_named(parsed$geneSets, parsed$geneSetsDF$pathway)

    g <- initializeList(parsed$geneSets, parsed$geneSetsDF, verbose = FALSE)
    expect_false(all(is.na(g@enrichmentScore$nlog10pval)))
})

test_that("parseFgsea accepts ORA results and reports missing columns", {
    pathways <- names(exampleGeneSets)[1:10]
    ora <- data.frame(pathway = pathways, padj = 0.01, foldEnrichment = 2)
    parsed <- parseFgsea(ora, exampleGeneSets)
    expect_equal(parsed$geneSetsDF$enrichment_score[1], log2(2 + 1e-6))

    expect_error(
        parseFgsea(data.frame(pathway = pathways), exampleGeneSets),
        "missing required column"
    )
})

test_that("parsePairedGSEA makes one source per block", {
    pathways <- names(exampleGeneSets)[1:20]
    ora <- data.frame(
        pathway = pathways,
        padj_expression = rep(c(0.01, 0.5), 10),
        enrichment_score_expression = 1,
        padj_splicing = 0.01,
        enrichment_score_splicing = -1
    )
    parsed <- parsePairedGSEA(ora, exampleGeneSets, cutoffPaired = NULL)
    expect_equal(sort(unique(parsed$geneSetsDF$source)),
        c("expression", "splicing"))
    expect_equal(nrow(parsed$geneSetsDF), 30)
    expect_error(parsePairedGSEA(ora, exampleGeneSets), "padj_paired")
})

test_that("getGeneSets returns Entrez ids", {
    skip_on_cran()
    skip_if_not_installed("msigdbr", "10.0.0")
    sets <- getGeneSets(collection = "H", geneIdType = "entrez_gene")
    expect_type(sets[[1]], "character")
    expect_true(all(grepl("^[0-9]+$", sets[[1]])))
})

test_that("clusterProfiler results are parsed with their term names", {
    skip_if_not_installed("clusterProfiler")
    sets <- exampleGeneSets
    ids <- sprintf("SET:%03d", seq_along(sets))
    term2gene <- data.frame(
        term = rep(ids, lengths(sets)),
        gene = unlist(sets, use.names = FALSE)
    )
    term2name <- data.frame(term = ids, name = names(sets))

    genes <- unique(unlist(sets[1:10]))
    ora <- suppressMessages(clusterProfiler::enricher(
        genes, TERM2GENE = term2gene, TERM2NAME = term2name,
        minGSSize = 5, maxGSSize = 5000
    ))
    parsed <- parseClusterProfiler(ora, cutoff = 0.05, source = "ORA")
    df <- parsed$geneSetsDF
    expect_true(all(df$padj < 0.05))
    expect_equal(df$description, names(sets)[match(df$pathway, ids)])
    expect_equal(names(parsed$geneSets), df$pathway)
    expect_setequal(parsed$geneSets[[1]], intersect(
        sets[[match(df$pathway[1], ids)]], ora@universe
    ))
    full <- ora@result[match(df$pathway, ora@result$ID), ]
    expect_equal(
        df$enrichment_score,
        log2(ratioValue(full$GeneRatio) / ratioValue(full$BgRatio))
    )
    expect_equal(unique(df$source), "ORA")

    g <- initializeList(parsed$geneSets, df, verbose = FALSE)
    expect_equal(
        unname(geneSetLabelText(g)[df$pathway]),
        df$description
    )

    ranks <- sort(stats::setNames(
        seq(3, -3, length.out = length(unique(term2gene$gene))),
        unique(term2gene$gene)
    ), decreasing = TRUE)
    gsea <- suppressWarnings(suppressMessages(clusterProfiler::GSEA(
        ranks, TERM2GENE = term2gene, TERM2NAME = term2name,
        minGSSize = 5, maxGSSize = 5000, pvalueCutoff = 1, seed = TRUE,
        verbose = FALSE
    )))
    parsedGsea <- parseClusterProfiler(gsea, cutoff = 1)
    expect_equal(
        parsedGsea$geneSetsDF$enrichment_score,
        gsea@result$NES[match(parsedGsea$geneSetsDF$pathway, gsea@result$ID)]
    )

    expect_error(parseClusterProfiler(data.frame()), "enrichResult")
    expect_error(parseClusterProfiler(ora, cutoff = 2), "cutoff")
    nothing <- ora
    nothing@result$p.adjust <- 1
    expect_error(parseClusterProfiler(nothing), "No terms")
})
