## Shared test fixtures. Clustering is independent of the 'source' column, so
## objects with one or three sources are derived from the shipped example by
## editing its enrichment table.

data(
    exampleGsList, exampleGeneSets, exampleEnrichment,
    package = "geneSetSimplifyR", envir = environment()
)

smallInput <- function(n = 60) {
    sets <- exampleGeneSets[seq_len(n)]
    df <- as.data.frame(exampleEnrichment)
    df <- df[df$pathway %in% names(sets), , drop = FALSE]
    list(sets = sets, df = df)
}

oneSourceGsList <- function() {
    g <- exampleGsList
    es <- g@enrichmentScore
    es <- es[!duplicated(es$pathway), , drop = FALSE]
    es$source <- NA
    g@enrichmentScore <- es
    g
}

threeSourceGsList <- function() {
    g <- exampleGsList
    es <- g@enrichmentScore
    extra <- es[seq(1, nrow(es), by = 3), , drop = FALSE]
    extra$source <- "Third"
    extra$enrichment_score <- -extra$enrichment_score
    g@enrichmentScore <- rbind(es, extra)
    g
}

withoutPvalues <- function(g) {
    g@enrichmentScore$pval <- NA
    g@enrichmentScore$nlog10pval <- NA
    g
}

withPvalues <- function(g) {
    es <- g@enrichmentScore
    es$pval <- seq(1e-4, 0.05, length.out = nrow(es))
    es$nlog10pval <- -log10(es$pval)
    g@enrichmentScore <- es
    g
}

## Draw a plot to a null device so that errors in rendering surface
renderPlot <- function(p) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    print(p)
    invisible(TRUE)
}

## Run code while muffling the warning that the selected resolution is at the
## edge of the tested grid (tested on its own in test-clusterGeneSets.R)
withoutEdgeWarning <- function(expr) {
    withCallingHandlers(expr, warning = function(w) {
        if (grepl("one tested", conditionMessage(w), fixed = TRUE)) {
            invokeRestart("muffleWarning")
        }
    })
}

## Synthetic gene sets with planted modules: each module has its own pool of
## genes, and its gene sets draw most genes from that pool plus a little
## noise. Gene sets are named by GO-like ids; the descriptions share the
## theme of their module.
plantedModules <- function(nModules = 10, setsPerModule = 20, seed = 1) {
    themes <- c(
        "DNA replication", "immune response", "lipid metabolism",
        "cell cycle", "N-linked glycosylation", "RNA splicing",
        "muscle contraction", "axon guidance", "heme biosynthesis",
        "protein folding"
    )[seq_len(nModules)]
    prefixes <- c(
        "alpha", "beta", "gamma", "delta", "epsilon", "zeta", "eta", "theta",
        "iota", "kappa", "lambda", "mu", "nu", "xi", "omicron", "pi", "rho",
        "sigma", "tau", "upsilon"
    )[seq_len(setsPerModule)]

    withr::with_seed(seed, {
        allGenes <- paste0("G", seq_len(nModules * 40))
        pools <- split(allGenes, rep(seq_len(nModules), each = 40))
        sets <- list()
        info <- list()
        for (m in seq_len(nModules)) {
            for (j in seq_len(setsPerModule)) {
                id <- sprintf("GO:%07d", (m - 1) * setsPerModule + j)
                sets[[id]] <- unique(c(
                    sample(pools[[m]], 20),
                    sample(allGenes, 2)
                ))
                info[[id]] <- data.frame(
                    pathway = id,
                    module = m,
                    description = paste(prefixes[j], themes[m]),
                    enrichment_score = m
                )
            }
        }
    })

    list(sets = sets, df = do.call(rbind, unname(info)), themes = themes)
}
