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
#'     oraResult       = oraResult,
#'     geneSets        = exampleGeneSets,
#'     cutoffExp      = 0.05,
#'     cutoffSplicing = 0.05,
#'     cutoffPaired   = NULL
#' )
#' table(parsed$geneSetsDF$source)
#' gss <- geneSetSimplifyR(
#'     geneSets = parsed$geneSets,
#'     geneSetsDF   = parsed$geneSetsDF,
#'     resolution   = 1.1,
#'     verbose      = FALSE
#' )
#'
#' @export
parsePairedGSEA <- function(
    oraResult,
    geneSets,
    cutoffExp      = 0.05,
    cutoffSplicing = 0.05,
    cutoffPaired   = 0.05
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

    # Drop pathways not in geneSets (warn the user once with a sample)
    uniquePaths   <- unique(geneSetsDF$pathway)
    missingPaths  <- setdiff(uniquePaths, names(geneSets))
    if (length(missingPaths)) {
        warning(
            length(missingPaths),
            " pathway(s) in oraResult are not in 'geneSets' and will be ",
            "dropped (first 5: ", toString(utils::head(missingPaths, 5)), ").",
            call. = FALSE
        )
        geneSetsDF  <- geneSetsDF[
            geneSetsDF$pathway %in% names(geneSets), , drop = FALSE
        ]
        uniquePaths <- unique(geneSetsDF$pathway)
    }

    if (!length(uniquePaths)) {
        stop("After dropping pathways not in 'geneSets', no pathways remain.")
    }

    list(
        geneSets = geneSets[uniquePaths],
        geneSetsDF   = geneSetsDF
    )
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
#'     geneSets    = exampleGeneSets,
#'     cutoff      = 0.05,
#'     source      = "treatmentA"
#' )
#' head(parsed$geneSetsDF)
#' gss <- geneSetSimplifyR(
#'     geneSets = parsed$geneSets,
#'     geneSetsDF   = parsed$geneSetsDF,
#'     resolution   = 1.1,
#'     verbose      = FALSE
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
    if (!is.numeric(cutoff) || length(cutoff) != 1 || cutoff <= 0 ||
        cutoff > 1) {
        stop(sprintf("'cutoff' must be a single number in (0, 1] (got: %s).",
            toString(cutoff)))
    }
    if (!is.character(source) || length(source) != 1 || !nzchar(source)) {
        stop("'source' must be a single non-empty character string.")
    }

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

    # Drop pathways not in geneSets (warn once with a sample)
    uniquePaths  <- unique(geneSetsDF$pathway)
    missingPaths <- setdiff(uniquePaths, names(geneSets))
    if (length(missingPaths)) {
        warning(
            length(missingPaths),
            " pathway(s) in fgseaResult are not in 'geneSets' and will be ",
            "dropped (first 5: ", toString(utils::head(missingPaths, 5)), ").",
            call. = FALSE
        )
        geneSetsDF  <- geneSetsDF[
            geneSetsDF$pathway %in% names(geneSets), , drop = FALSE
        ]
        uniquePaths <- unique(geneSetsDF$pathway)
    }

    if (!length(uniquePaths)) {
        stop("After dropping pathways not in 'geneSets', no pathways remain.")
    }

    list(
        geneSets = geneSets[uniquePaths],
        geneSetsDF   = geneSetsDF
    )
}
