#' Initialize gene sets list
#'
#' @description Initialize a 'gsList' object from a dataframe with gene sets and
#'   enrichment scores and a gene sets database.
#'
#' @param geneSets A list containing the gene sets to be analyzed. The name
#'   of each element in the list should be a gene set and each element should
#'   contain the genes belonging to that gene set. Alternatively, the path to a
#'   GMT file with the gene sets (read with [fgsea::gmtPathways()]), or a
#'   `GSEABase::GeneSetCollection` (read with `GSEABase::geneIds()`).
#' @param geneSetsDF Optional data.frame with gene sets and enrichment scores
#'   that can be useful for downstream visualization (both for effect size and
#'   direction and if multiple conditions are analyzed). Should have a column
#'   named 'pathway' containing the gene sets and a column named
#'   'enrichment_score' or 'NES' with the enrichment of each gene set.
#'   Optionally have a column named 'pval' or 'pvalue' with the p-value of each
#'   gene set; a 'nlog10pval' column with the -log10 transformed p-values is
#'   added automatically and is used by default by the plotting functions that
#'   summarize scores (e.g. 'plotHeatmap()'). p-values must lie between 0 and 1.
#'   A p-value of 0 is transformed as the smallest positive double (giving about
#'   307.7) rather than infinity. Optionally have a column named 'source'
#'   indicating the source of each gene set. This allows for analysis of
#'   multi-conditional data throughout the entire workflow and is also supported
#'   by many plotting functions. If a gene-set was found in multiple conditions
#'   there should be multiple rows for the same 'pathway' indicating its
#'   respective source and corresponding enrichment_score. Each combination of
#'   'pathway' and 'source' may appear only once. Any other numeric column is
#'   kept and can be plotted via the 'plotFrom' argument of the plotting
#'   functions. List columns (e.g. 'leadingEdge' from fgsea) are dropped.
#'   Optionally have a column named 'description' with a readable name for
#'   each gene set, used instead of the gene-set name to make the cluster
#'   labels and in [plotClusterLabels()] (see Details). See the vignette for
#'   examples.
#' @param verbose a logic indicating whether to print progress statements.
#'   Defaults to TRUE.
#'
#' @details Gene sets without any gene are removed with a warning. Missing gene
#'   ids (`NA` or empty strings) are ignored. Gene sets, genes and the rows of
#'   `geneSetsDF` are sorted by name, so the results do not depend on their
#'   order.
#'
#'   **Descriptions.** Cluster labels are made from the words of the gene-set
#'   names, which does not work when the gene sets are named by database ids
#'   (e.g. `GO:0006260`, as in the results of `clusterProfiler` or of
#'   `fgsea::fora()` on GO). Give the term names (e.g. "DNA replication") in a
#'   'description' column of `geneSetsDF` instead: they are used for the labels
#'   while the ids stay the keys. Gene sets without a description (`NA` or
#'   empty) use their name. A gene set should have one description (the same
#'   in every source). Use term names, not the description field of a GMT
#'   file, which is often a link or a description of an experiment: links are
#'   refused, and long descriptions give a warning. [parseClusterProfiler()]
#'   fills the column from the `Description` of `clusterProfiler` results.
#'
#' @return 'gsList' object with a gene sets dataframe and enrichment scores for
#'   each gene set.
#' @export
#'
#' @examples
#' data(exampleGeneSets, exampleEnrichment)
#' gsListObject <- initializeList(
#'     geneSets = exampleGeneSets,
#'     geneSetsDF = exampleEnrichment
#' )
#' gsListObject
#'
#' # Gene sets can also be read from a GMT file
#' gmtFile <- tempfile(fileext = ".gmt")
#' writeLines(
#'     vapply(names(exampleGeneSets), function(name) {
#'         paste(c(name, "", exampleGeneSets[[name]]), collapse = "\t")
#'     }, character(1)),
#'     gmtFile
#' )
#' gsListObject <- initializeList(gmtFile, exampleEnrichment, verbose = FALSE)
initializeList <- function(
    geneSets,
    geneSetsDF = NULL,
    verbose = TRUE
    ) {

    if(verbose) {
        message("Checking input...")
    }

    geneSets <- readGeneSets(geneSets)
    noTable <- is.null(geneSetsDF)
    geneSetsDF <- checkEnrichmentTable(geneSetsDF, names(geneSets), verbose)
    pathways <- if (noTable) names(geneSets) else unique(geneSetsDF$pathway)

    emptySets <- pathways[lengths(geneSets[pathways]) == 0]
    if (length(emptySets)) {
        warning(
            length(emptySets),
            " gene set(s) contain no genes and were removed: ",
            quoteAndCollapse(utils::head(emptySets, 5)),
            if (length(emptySets) > 5) ", ..." else "", ".",
            call. = FALSE
        )
        pathways <- setdiff(pathways, emptySets)
        geneSetsDF <-
            geneSetsDF[geneSetsDF$pathway %in% pathways, , drop = FALSE]
    }

    if (!length(pathways)) {
        stop("No gene sets with genes are left to analyze.")
    }

    if(verbose) {
        message("Input is valid. Initializing gsList object...")
    }

    ### Sorted, so the clustering does not depend on the input order
    pathways <- sort(pathways, method = "radix")
    geneSetsDF <- geneSetsDF[
        order(geneSetsDF$pathway, geneSetsDF$source, method = "radix"),
        ,
        drop = FALSE
    ]
    rownames(geneSetsDF) <- NULL

    membership <- membershipMatrix(geneSets[pathways])
    numberOfSources <- dplyr::n_distinct(geneSetsDF$source)

    pkgVersion <- tryCatch(
        as.character(utils::packageVersion("geneSetSimplifyR")),
        error = function(e) NA_character_
    )

    res <- methods::new(
        "gsList",
        membership = membership,
        enrichmentScore = geneSetsDF,
        metadata = list(
            n_genes = nrow(membership),
            n_pathways = ncol(membership),
            n_sources = numberOfSources,
            package_version = pkgVersion,
            initialized_at = Sys.time()
        )
    )

    if(verbose) {
        message(
            "gsList object created with ", nrow(membership),
            " genes and ", ncol(membership), " gene sets from ",
            numberOfSources, " sources"
        )
        message("Initialization of gsList object DONE")
    }

    return(res)
}

#' Read and check the gene sets given to initializeList()
#'
#' @param geneSets A named list of gene sets, the path to a GMT file or a
#'   GeneSetCollection.
#' @return A named list of unique, non-missing gene ids per gene set.
#' @keywords internal
#' @noRd
readGeneSets <- function(geneSets) {
    ### Gene sets, possibly from a GMT file or a GeneSetCollection
    if (methods::is(geneSets, "GeneSetCollection")) {
        if (!requireNamespace("GSEABase", quietly = TRUE)) {
            stop(
                "Package 'GSEABase' is needed to read a GeneSetCollection. ",
                "Install it with BiocManager::install(\"GSEABase\")."
            )
        }
        geneSets <- GSEABase::geneIds(geneSets)
    }
    if (is.character(geneSets) && length(geneSets) == 1L) {
        if (!file.exists(geneSets)) {
            stop(
                "'geneSets' should be a named list of gene sets or the ",
                "path to a GMT file. File not found: ", geneSets
            )
        }
        geneSets <- fgsea::gmtPathways(geneSets)
    }

    if (!is.list(geneSets) || is.data.frame(geneSets) ||
        !length(geneSets)) {
        stop("'geneSets' should be a non-empty named list of gene sets.")
    }

    geneSetNames <- names(geneSets)
    if (is.null(geneSetNames) || anyNA(geneSetNames) ||
        any(!nzchar(geneSetNames))) {
        stop(
            "Every element of 'geneSets' should be named with its gene ",
            "set name."
        )
    }

    duplicatedNames <- unique(geneSetNames[duplicated(geneSetNames)])
    if (length(duplicatedNames)) {
        stop(
            "Gene set names in 'geneSets' should be unique. Duplicated: ",
            quoteAndCollapse(utils::head(duplicatedNames, 5)),
            if (length(duplicatedNames) > 5) ", ..." else "", "."
        )
    }

    if (!all(vapply(geneSets, is.character, logical(1)))) {
        stop(
            "each element in the 'geneSets' should contain a character ",
            "vector"
        )
    }

    geneSets <- lapply(geneSets, function(genes) {
        unique(genes[!is.na(genes) & nzchar(genes)])
    })

    geneSets
}

#' Check the enrichment table given to initializeList()
#'
#' Standardizes the column names (`NES` -> `enrichment_score`, `pvalue` ->
#' `pval`), adds `nlog10pval` and `source`, drops list columns and checks the
#' values.
#'
#' @param geneSetsDF The enrichment table, or `NULL`.
#' @param geneSetNames Names of the gene sets.
#' @param verbose Logical.
#' @return The checked table, as a plain data.frame.
#' @keywords internal
#' @noRd
checkEnrichmentTable <- function(geneSetsDF, geneSetNames, verbose = TRUE) {
    noTable <- is.null(geneSetsDF)
    if (noTable) {
        geneSetsDF <- data.frame(
            pathway = geneSetNames,
            enrichment_score = NA,
            stringsAsFactors = FALSE
        )
    }

    if (!is.data.frame(geneSetsDF)) {
        stop("'geneSetsDF' should be a data.frame (or NULL).")
    }

    # Plain data.frame: avoids data.table/tibble specific subsetting rules
    geneSetsDF <- as.data.frame(geneSetsDF, stringsAsFactors = FALSE)

    if(! 'pathway' %in% colnames(geneSetsDF)) {
        stop("Column 'pathway' was not found in geneSetsDF.")
    }
    geneSetsDF$pathway <- as.character(geneSetsDF$pathway)

    ### Drop list columns such as fgsea's 'leadingEdge'
    isListColumn <- vapply(geneSetsDF, is.list, logical(1))
    if (any(isListColumn)) {
        if (verbose) {
            message(
                "Dropping list column(s) from 'geneSetsDF': ",
                quoteAndCollapse(colnames(geneSetsDF)[isListColumn]), "."
            )
        }
        geneSetsDF <- geneSetsDF[, !isListColumn, drop = FALSE]
    }

    geneSetsDF <- unique(geneSetsDF)

    geneSetsDF <- standardizeScores(geneSetsDF, verbose)
    geneSetsDF <- addSourceColumn(geneSetsDF, verbose)

    if ('description' %in% colnames(geneSetsDF)) {
        geneSetsDF$description <- checkDescriptions(geneSetsDF)
    }

    ### Drop columns added downstream; the rest stay available to 'plotFrom'
    reservedColumns <- intersect(
        colnames(geneSetsDF),
        c('cluster', 'initial_cluster_label')
    )
    if( length(reservedColumns) ) {
        warning(
            "The following column(s) of 'geneSetsDF' are reserved for ",
            "internal use and were removed: ",
            quoteAndCollapse(reservedColumns), "."
        )

        geneSetsDF <- geneSetsDF[
            , setdiff(colnames(geneSetsDF), reservedColumns), drop = FALSE
        ]
    }

    duplicatedKeys <- duplicated(geneSetsDF[, c('pathway', 'source')])
    if (any(duplicatedKeys)) {
        stop(
            "Each combination of 'pathway' and 'source' should appear only ",
            "once in 'geneSetsDF', but these have several (different) rows: ",
            quoteAndCollapse(
                utils::head(unique(geneSetsDF$pathway[duplicatedKeys]), 5)
            ),
            if (sum(duplicatedKeys) > 5) ", ..." else "", "."
        )
    }

    if(!noTable){
        missingPathways <- setdiff(unique(geneSetsDF$pathway), geneSetNames)
        if (length(missingPathways)) {
            stop(
                length(missingPathways),
                " pathway(s) of 'geneSetsDF' are not in ",
                "'geneSets', e.g. ",
                quoteAndCollapse(utils::head(missingPathways, 5)), "."
            )
        }
    }

    geneSetsDF
}

#' Standard score columns of the enrichment table
#'
#' @return The table with numeric `enrichment_score`, `pval` and `nlog10pval`.
#' @keywords internal
#' @noRd
standardizeScores <- function(geneSetsDF, verbose = TRUE) {
    if(! 'enrichment_score' %in% colnames(geneSetsDF)) {
        if( 'NES' %in% colnames(geneSetsDF) ) {
            if (verbose) {
                message(
                    "enrichment_score was not found in the dataframe. ",
                    "Use NES instead."
                )
            }
            geneSetsDF$enrichment_score <- geneSetsDF$NES
            geneSetsDF$NES <- NULL
        } else {
            geneSetsDF$enrichment_score <- NA
        }
    }
    if (!all(is.na(geneSetsDF$enrichment_score)) &&
        !is.numeric(geneSetsDF$enrichment_score)) {
        stop("Column 'enrichment_score' of 'geneSetsDF' should be numeric.")
    }

    if(! 'pval' %in% colnames(geneSetsDF)) {
        if( 'pvalue' %in% colnames(geneSetsDF) ) {
            if (verbose) {
                message(
                    "pval was not found in the dataframe. Use pvalue instead."
                )
            }
            geneSetsDF$pval <- geneSetsDF$pvalue
            geneSetsDF$pvalue <- NULL
        } else {
            geneSetsDF$pval <- NA
        }
    }

    if (!all(is.na(geneSetsDF$pval))) {
        if (!is.numeric(geneSetsDF$pval)) {
            stop(
                "Column 'pval' (or 'pvalue') of 'geneSetsDF' should be numeric."
            )
        }
        if (any(geneSetsDF$pval < 0 | geneSetsDF$pval > 1, na.rm = TRUE)) {
            stop(
                "Column 'pval' (or 'pvalue') of 'geneSetsDF' should be ",
                "between 0 and 1."
            )
        }
    }

    # p-values of 0 are floored to avoid Inf; without p-values the column is NA,
    # which the plotting functions skip
    if(! 'nlog10pval' %in% colnames(geneSetsDF)) {
        geneSetsDF$nlog10pval <- -log10(
            pmax(as.numeric(geneSetsDF$pval), .Machine$double.xmin)
        )
    }

    geneSetsDF
}

#' Check or add the source column of the enrichment table
#'
#' @return The table with a character `source` column (`NA` for one source).
#' @keywords internal
#' @noRd
addSourceColumn <- function(geneSetsDF, verbose = TRUE) {
    if( 'source' %in% colnames(geneSetsDF) ) {
        if (anyNA(geneSetsDF$source)) {
            stop(
                "Column 'source' of 'geneSetsDF' should not contain ",
                "missing values."
            )
        }
        geneSetsDF$source <- as.character(geneSetsDF$source)
        numberOfSources <- dplyr::n_distinct(geneSetsDF$source)

        if(verbose) {
            message(numberOfSources, " different sources found.")
        }

    }  else {
        geneSetsDF$source <- NA

        if(verbose) {
            message(
                "Assuming all gene-sets are from same source ",
                "(multiple sources are supported)"
            )
        }
    }

    geneSetsDF
}

#' Sparse gene x gene-set membership matrix
#'
#' @param geneSets Named list of gene sets without duplicated genes, in the
#'   order of the columns.
#' @return A `dgCMatrix` with genes (sorted) as rows and gene sets as columns;
#'   1 if the gene is in the gene set.
#' @keywords internal
#' @noRd
membershipMatrix <- function(geneSets) {
    allGenes <- unlist(geneSets, use.names = FALSE)
    genes <- sort(unique(allGenes), method = "radix")

    Matrix::sparseMatrix(
        i = match(allGenes, genes),
        j = rep(seq_along(geneSets), lengths(geneSets)),
        x = 1,
        dims = c(length(genes), length(geneSets)),
        dimnames = list(genes, names(geneSets))
    )
}

#' Check the 'description' column of geneSetsDF
#'
#' @param geneSetsDF The enrichment table, with `pathway` and `description`.
#' @return The descriptions as a character vector.
#' @keywords internal
#' @noRd
checkDescriptions <- function(geneSetsDF) {
    description <- geneSetsDF$description
    if (is.factor(description)) {
        description <- as.character(description)
    }
    if (!is.character(description) && !all(is.na(description))) {
        stop("Column 'description' of 'geneSetsDF' should hold text.")
    }
    description <- trimws(as.character(description))

    given <- !is.na(description) & nzchar(description)
    isLink <- grepl("^(https?://|www[.])", description, ignore.case = TRUE)
    if (any(isLink & given)) {
        stop(
            "Column 'description' of 'geneSetsDF' should hold readable names ",
            "of the gene sets (e.g. 'DNA replication'), not links: ",
            quoteAndCollapse(utils::head(description[isLink & given], 3)), "."
        )
    }

    nDescriptions <- tapply(
        description[given], geneSetsDF$pathway[given],
        function(d) length(unique(d))
    )
    if (any(nDescriptions > 1)) {
        stop(
            "Each gene set should have one description, but these have ",
            "several: ",
            quoteAndCollapse(utils::head(names(which(nDescriptions > 1)), 5)),
            "."
        )
    }

    nWords <- lengths(strsplit(description[given], "\\s+"))
    if (length(nWords) && stats::median(nWords) > 25) {
        warning(
            "The descriptions in 'geneSetsDF' are long (median ",
            stats::median(nWords), " words). Labels are made from all their ",
            "words; short term names such as 'DNA replication' work best.",
            call. = FALSE
        )
    }

    description
}
