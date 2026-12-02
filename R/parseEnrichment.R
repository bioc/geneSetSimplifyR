#' Parse pairedGSEA results into geneSetSimplifyR input
#'
#' @description Converts `pairedGSEA::paired_ora()` output into the two inputs
#'   `geneSetSimplifyR()` needs: `geneSets` and `geneSetsDF` (with `source`,
#'   `pathway`, `enrichment_score`). Each of the three blocks (expression,
#'   splicing, paired) is filtered by its own padj cutoff and added as a
#'   separate `source`. Pathways passing multiple cutoffs appear once per
#'   source.
#'
#' @param oraResult Data frame from `pairedGSEA::paired_ora()`. Needs a
#'   `pathway` column plus `padj_<block>` and `enrichment_score_<block>`
#'   columns for each enabled block.
#' @param geneSets Named list of gene-set memberships (the same one passed to
#'   `pairedGSEA::paired_ora()`).
#' @param cutoffExp padj cutoff for the expression block, or `NULL` to skip
#'   using expression. Default 0.05.
#' @param cutoffSplicing padj cutoff for the splicing block, or `NULL` to
#'   skip using splicing. Default 0.05.
#' @param cutoffPaired padj cutoff for the paired block, or `NULL` to skip
#'   it. Default 0.05.
#'
#' @return A list with:
#'   \describe{
#'     \item{`geneSets`}{`geneSets` filtered to pathways passing at least
#'       one cutoff.}
#'     \item{`geneSetsDF`}{Long-format data frame: `source`, `pathway`,
#'       `enrichment_score`, `padj` and `pval` (when `oraResult` has
#'       `pval_<block>` columns). One row per (pathway, source).}
#'   }
#'
#' @examples
#' data(exampleGeneSets)
#' # A small table in the format of pairedGSEA::paired_ora() output
#' pathways <- names(exampleGeneSets)[1:90]
#' oraResult <- data.frame(
#'     pathway = pathways,
#'     padj_expression = rep(c(0.01, 0.2), 45),
#'     enrichment_score_expression = seq(-2, 2, length.out = 90),
#'     padj_splicing = rep(c(0.2, 0.01, 0.01), 30),
#'     enrichment_score_splicing = seq(2, -2, length.out = 90),
#'     padj_paired = 1,
#'     enrichment_score_paired = 0
#' )
#' parsed <- parsePairedGSEA(
#'     oraResult = oraResult,
#'     geneSets = exampleGeneSets,
#'     cutoffExp = 0.05,
#'     cutoffSplicing = 0.05,
#'     cutoffPaired = NULL
#' )
#' table(parsed$geneSetsDF$source)
#' gss <- geneSetSimplifyR(
#'     geneSets = parsed$geneSets,
#'     geneSetsDF = parsed$geneSetsDF,
#'     resolution = 1.1,
#'     verbose = FALSE
#' )
#'
#' @export
parsePairedGSEA <- function(
    oraResult,
    geneSets,
    cutoffExp = 0.05,
    cutoffSplicing = 0.05,
    cutoffPaired = 0.05
    ) {
    if (missing(oraResult) || is.null(oraResult)) {
        stop("'oraResult' is required.")
    }
    if (missing(geneSets) || is.null(geneSets)) {
        stop(
            "'geneSets' is required -- pass the same gene_sets list you used ",
            "when running pairedGSEA::paired_ora()."
        )
    }
    if (!is.list(geneSets) || is.null(names(geneSets))) {
        stop(
            "'geneSets' should be a named list (pathway name -> character ",
            "vector of gene IDs)."
        )
    }

    oraDF <- as.data.frame(oraResult, stringsAsFactors = FALSE)

    if (!"pathway" %in% colnames(oraDF)) {
        stop("'oraResult' must contain a 'pathway' column.")
    }

    blocks <- list(
        list(cutoff = cutoffExp, tag = "expression", source = "expression",
            arg = "cutoffExp"),
        list(cutoff = cutoffSplicing, tag = "splicing", source = "splicing",
            arg = "cutoffSplicing"),
        list(cutoff = cutoffPaired, tag = "paired", source = "paired",
            arg = "cutoffPaired")
    )

    longRows <- list()
    for (b in blocks) {
        if (is.null(b$cutoff)) next
        if (!is.numeric(b$cutoff) || length(b$cutoff) != 1 ||
            b$cutoff <= 0 || b$cutoff > 1) {
            stop(
                "Cutoff for '", b$source, "' must be a single number in ",
                "(0, 1] (got: ", toString(b$cutoff), ")."
            )
        }

        padjCol <- paste0("padj_", b$tag)
        esCol   <- paste0("enrichment_score_", b$tag)

        if (!padjCol %in% colnames(oraDF)) {
            stop(
                "Column '", padjCol, "' not found in oraResult -- cannot ",
                "apply cutoff for '", b$source, "'. Set ", b$arg,
                " = NULL to skip this block."
            )
        }
        if (!esCol %in% colnames(oraDF)) {
            stop(sprintf("Column '%s' not found in oraResult.", esCol))
        }

        keep <- !is.na(oraDF[[padjCol]]) & oraDF[[padjCol]] < b$cutoff
        if (any(keep)) {
            blockRows <- data.frame(
                source           = b$source,
                pathway          = oraDF$pathway[keep],
                enrichment_score = oraDF[[esCol]][keep],
                padj             = oraDF[[padjCol]][keep],
                stringsAsFactors = FALSE
            )
            pvalCol <- paste0("pval_", b$tag)
            blockRows$pval <- if (pvalCol %in% colnames(oraDF)) {
                oraDF[[pvalCol]][keep]
            } else {
                NA_real_
            }
            longRows[[b$source]] <- blockRows
        }
    }

    if (!length(longRows)) {
        stop(
            "No pathways passed any of the enabled cutoffs. Try relaxing the ",
            "cutoffs or check the input."
        )
    }

    geneSetsDF <- do.call(rbind, longRows)
    rownames(geneSetsDF) <- NULL

    keepKnownPathways(geneSetsDF, geneSets, "oraResult")
}


#' Parse fgsea results into geneSetSimplifyR input
#'
#' @description Converts [fgsea::fgsea()] output into the two inputs
#'   `geneSetSimplifyR()` needs: `geneSets` and `geneSetsDF` (with
#'   `source`, `pathway`, `enrichment_score`). To combine several fgsea runs
#'   into one multi-source analysis, call this function once per run with a
#'   distinct `source` label and `rbind()` the resulting `geneSetsDF`s.
#'
#' @param fgseaResult Output of `fgsea::fgsea()` or `fgsea::fora()`. Must
#'   contain `pathway` and `padj` columns, and either `NES` (GSEA) or
#'   `foldEnrichment` (over-representation analysis, used as
#'   `log2(foldEnrichment)`).
#' @param geneSets Named list of gene-set memberships (the same one passed to
#'   `fgsea::fgsea()`).
#' @param cutoff padj threshold for filtering pathways. Default 0.05.
#' @param source Label written to the `source` column of `geneSetsDF`. Use a
#'   distinct value per run when combining multiple analyses. Default
#'   `"fgsea"`.
#'
#' @return A list with:
#'   \describe{
#'     \item{`geneSets`}{`geneSets` filtered to pathways passing the
#'       cutoff.}
#'     \item{`geneSetsDF`}{Long-format data frame: `source`, `pathway`,
#'       `enrichment_score` (fgsea's NES), `pval` (when present) and `padj`.
#'       One row per pathway.}
#'   }
#'
#' @examples
#' data(exampleGeneSets)
#' # A small table in the format of fgsea::fgsea() output
#' pathways <- names(exampleGeneSets)[1:90]
#' fgseaRes <- data.frame(
#'     pathway = pathways,
#'     pval = rep(c(0.001, 0.01, 0.3), 30),
#'     padj = rep(c(0.004, 0.03, 0.5), 30),
#'     NES = seq(-2.5, 2.5, length.out = 90)
#' )
#' parsed <- parseFgsea(
#'     fgseaResult = fgseaRes,
#'     geneSets = exampleGeneSets,
#'     cutoff = 0.05,
#'     source = "treatmentA"
#' )
#' head(parsed$geneSetsDF)
#' gss <- geneSetSimplifyR(
#'     geneSets = parsed$geneSets,
#'     geneSetsDF = parsed$geneSetsDF,
#'     resolution = 1.1,
#'     verbose = FALSE
#' )
#'
#' @export
parseFgsea <- function(
    fgseaResult,
    geneSets,
    cutoff = 0.05,
    source = "fgsea"
    ) {
    if (missing(fgseaResult) || is.null(fgseaResult)) {
        stop("'fgseaResult' is required.")
    }
    if (missing(geneSets) || is.null(geneSets)) {
        stop(
            "'geneSets' is required -- pass the same pathways list you used ",
            "when running fgsea::fgsea()."
        )
    }
    if (!is.list(geneSets) || is.null(names(geneSets))) {
        stop(
            "'geneSets' should be a named list (pathway name -> character ",
            "vector of gene IDs)."
        )
    }
    checkParserArguments(cutoff, source)

    df <- as.data.frame(fgseaResult, stringsAsFactors = FALSE)

    requiredCols <- c("pathway", "padj", "NES")
    missingCols  <- setdiff(requiredCols, colnames(df))
    if (length(missingCols)) {
        if (length(missingCols) == 1 &&
            missingCols == "NES" &&
            "foldEnrichment" %in% colnames(df)){
            df$NES <- log2(df$foldEnrichment + 1e-6)
        } else {
            stop(sprintf("'fgseaResult' is missing required column(s): %s.",
                toString(missingCols)))
        }
    }

    keep <- !is.na(df$padj) & df$padj < cutoff
    if (!any(keep)) {
        stop(sprintf("No pathways passed the cutoff (padj < %s).", cutoff))
    }

    geneSetsDF <- data.frame(
        source           = source,
        pathway          = df$pathway[keep],
        enrichment_score = df$NES[keep],
        stringsAsFactors = FALSE
    )
    if ("pval" %in% colnames(df)) {
        geneSetsDF$pval <- df$pval[keep]
    }
    geneSetsDF$padj <- df$padj[keep]

    keepKnownPathways(geneSetsDF, geneSets, "fgseaResult")
}

#' Parse clusterProfiler results into geneSetSimplifyR input
#'
#' @description Converts the result of a `clusterProfiler` or `DOSE`
#'   enrichment analysis into the two inputs `geneSetSimplifyR()` needs:
#'   `geneSets` and `geneSetsDF`. Over-representation results
#'   (`enrichResult`, e.g. from `clusterProfiler::enrichGO()`,
#'   `clusterProfiler::enricher()` or `clusterProfiler::enrichKEGG()`) and
#'   gene-set enrichment results (`gseaResult`, e.g. from
#'   `clusterProfiler::gseGO()` or `clusterProfiler::GSEA()`) are supported.
#'   The term ids (`ID`) are the gene-set names, and the term names
#'   (`Description`) go into the `description` column, which is used for the
#'   cluster labels (see [initializeList()]). To combine several analyses,
#'   call this function once per result with a distinct `source` and
#'   `rbind()` the `geneSetsDF`s.
#'
#' @param result An `enrichResult` or `gseaResult` object. All tested terms
#'   are read (its `result` slot), not only the ones that passed the cutoffs
#'   of the enrichment function.
#' @param cutoff Adjusted p-value (`p.adjust`) threshold for keeping terms.
#'   Default 0.05.
#' @param source Label written to the `source` column of `geneSetsDF`. Default
#'   `"clusterProfiler"`.
#'
#' @return A list with:
#'   \describe{
#'     \item{`geneSets`}{The genes of each term passing the cutoff (the
#'       `geneSets` slot of `result`), named by term id.}
#'     \item{`geneSetsDF`}{A data frame with `source`, `pathway` (term id),
#'       `description` (term name), `enrichment_score`, `pval` and `padj`.
#'       The enrichment score is the normalized enrichment score (`NES`) for a
#'       `gseaResult`, and `log2` of the fold enrichment (`GeneRatio /
#'       BgRatio`) for an `enrichResult`.}
#'   }
#'
#' @examples
#' if (requireNamespace("clusterProfiler", quietly = TRUE)) {
#'     data(exampleGeneSets)
#'     # Gene sets keyed by ids, as for GO or Reactome
#'     ids <- sprintf("SET:%03d", seq_along(exampleGeneSets))
#'     term2gene <- data.frame(
#'         term = rep(ids, lengths(exampleGeneSets)),
#'         gene = unlist(exampleGeneSets, use.names = FALSE)
#'     )
#'     term2name <- data.frame(term = ids, name = names(exampleGeneSets))
#'     # Over-representation of the genes of the first ten gene sets
#'     genes <- unique(unlist(exampleGeneSets[1:10]))
#'     ora <- clusterProfiler::enricher(
#'         genes, TERM2GENE = term2gene, TERM2NAME = term2name,
#'         minGSSize = 5, maxGSSize = 2000
#'     )
#'     parsed <- parseClusterProfiler(ora, cutoff = 0.05, source = "ORA")
#'     head(parsed$geneSetsDF)
#' }
#'
#' @export
parseClusterProfiler <- function(
    result,
    cutoff = 0.05,
    source = "clusterProfiler"
    ) {
    isOra <- methods::is(result, "enrichResult")
    if (!isOra && !methods::is(result, "gseaResult")) {
        stop(
            "'result' should be an 'enrichResult' or 'gseaResult' object, ",
            "e.g. from clusterProfiler::enrichGO() or clusterProfiler::gseGO()."
        )
    }
    checkParserArguments(cutoff, source)

    df <- as.data.frame(methods::slot(result, "result"),
        stringsAsFactors = FALSE)
    requiredCols <- c("ID", "Description", "pvalue", "p.adjust",
        if (isOra) c("GeneRatio", "BgRatio") else "NES")
    missingCols <- setdiff(requiredCols, colnames(df))
    if (length(missingCols)) {
        stop(
            "The result table of 'result' is missing column(s): ",
            toString(missingCols), "."
        )
    }

    keep <- !is.na(df$p.adjust) & df$p.adjust < cutoff
    if (!any(keep)) {
        stop(sprintf("No terms passed the cutoff (p.adjust < %s).", cutoff))
    }
    df <- df[keep, , drop = FALSE]

    enrichmentScore <- if (isOra) {
        log2(ratioValue(df$GeneRatio) / ratioValue(df$BgRatio))
    } else {
        df$NES
    }

    geneSetsDF <- data.frame(
        source = source,
        pathway = as.character(df$ID),
        description = as.character(df$Description),
        enrichment_score = enrichmentScore,
        pval = df$pvalue,
        padj = df$p.adjust,
        stringsAsFactors = FALSE
    )

    keepKnownPathways(
        geneSetsDF, methods::slot(result, "geneSets"), "result"
    )
}

#' Value of ratios written as "k/n"
#' @keywords internal
#' @noRd
ratioValue <- function(ratio) {
    parts <- strsplit(as.character(ratio), "/", fixed = TRUE)
    vapply(parts, function(p) as.numeric(p[1]) / as.numeric(p[2]), numeric(1))
}

#' Check the cutoff and source arguments of the parsers
#' @keywords internal
#' @noRd
checkParserArguments <- function(cutoff, source) {
    if (!is.numeric(cutoff) || length(cutoff) != 1 || is.na(cutoff) ||
        cutoff <= 0 || cutoff > 1) {
        stop(sprintf("'cutoff' must be a single number in (0, 1] (got: %s).",
            toString(cutoff)))
    }
    if (!is.character(source) || length(source) != 1 || is.na(source) ||
        !nzchar(source)) {
        stop("'source' must be a single non-empty character string.")
    }
    invisible(TRUE)
}

#' Keep the pathways that have gene sets
#'
#' Drops (with one warning) the pathways of the parsed table that are not in
#' `geneSets`.
#'
#' @param geneSetsDF Parsed enrichment table.
#' @param geneSets Named list of gene sets.
#' @param resultName Name of the parsed argument, for the messages.
#' @return The list returned by the parsers.
#' @keywords internal
#' @noRd
keepKnownPathways <- function(geneSetsDF, geneSets, resultName) {
    uniquePaths <- unique(geneSetsDF$pathway)
    missingPaths <- setdiff(uniquePaths, names(geneSets))
    if (length(missingPaths)) {
        warning(
            length(missingPaths),
            " pathway(s) in ", resultName, " are not in 'geneSets' and will ",
            "be dropped (first 5: ", toString(utils::head(missingPaths, 5)),
            ").",
            call. = FALSE
        )
        geneSetsDF <- geneSetsDF[
            geneSetsDF$pathway %in% names(geneSets), , drop = FALSE
        ]
        uniquePaths <- unique(geneSetsDF$pathway)
    }

    if (!length(uniquePaths)) {
        stop("After dropping pathways not in 'geneSets', no pathways remain.")
    }

    list(
        geneSets = geneSets[uniquePaths],
        geneSetsDF = geneSetsDF
    )
}
