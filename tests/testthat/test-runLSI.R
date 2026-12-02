## A gene sets x genes matrix large enough for irlba (2 * n < min(dim))
lsiInput <- function() {
    withr::with_seed(3, {
        Matrix::rsparsematrix(120, 300, density = 0.1, rand.x = runif)
    })
}

expectSameSingularValues <- function(result, A, n) {
    expect_equal(result$d, svd(as.matrix(A))$d[seq_len(n)], tolerance = 1e-4)
}

test_that("small problems use the exact SVD", {
    A <- lsiInput()[1:20, 1:30]
    result <- truncatedSVD(A, n = 15, verbose = FALSE)
    expectSameSingularValues(result, A, 15)
    expect_equal(dim(result$u), c(20L, 15L))
})

test_that("irlba is used when it converges", {
    A <- lsiInput()
    result <- truncatedSVD(A, n = 10, verbose = FALSE)
    expectSameSingularValues(result, A, 10)
})

test_that("a non-converging irlba falls back to another SVD", {
    A <- lsiInput()
    local_mocked_bindings(
        irlba = function(...) {
            warning("did not converge--results might be invalid!")
        },
        .package = "irlba"
    )
    messages <- capture_messages(
        result <- truncatedSVD(A, n = 10, verbose = TRUE)
    )
    expect_match(messages[1], "did not converge")
    expectSameSingularValues(result, A, 10)

    # Without RSpectra, the exact SVD is used
    local_mocked_bindings(hasRSpectra = function() FALSE)
    messages <- capture_messages(
        result <- truncatedSVD(A, n = 10, verbose = TRUE)
    )
    expect_match(messages[1], "full SVD")
    expectSameSingularValues(result, A, 10)
})

test_that("RSpectra is retried with more iterations before giving up", {
    skip_if_not_installed("RSpectra")
    A <- lsiInput()

    result <- svdsWithRetries(A, n = 10, verbose = FALSE)
    expectSameSingularValues(result, A, 10)

    calls <- 0
    local_mocked_bindings(
        svds = function(...) {
            calls <<- calls + 1
            stop("TridiagEigen: eigen decomposition failed")
        },
        .package = "RSpectra"
    )
    expect_error(
        svdsWithRetries(A, n = 10, verbose = FALSE),
        "failed to converge after 4 attempts"
    )
    expect_equal(calls, 4)
})

test_that("the TF-IDF transform matches Signac's method 1", {
    counts <- Matrix::sparseMatrix(
        i = c(1, 2, 2, 3), j = c(1, 1, 2, 2), x = 1, dims = c(3, 2),
        dimnames = list(c("g1", "g2", "g3"), c("s1", "s2"))
    )
    tfidf <- tfidfTransform(counts, scaleFactor = 1e4)
    # tf = 1 / set size, idf = number of sets / sets containing the gene
    expected <- log1p(1e4 * c(
        g1 = 1 / 2 * 2 / 1, g2 = 1 / 2 * 2 / 2, g3 = 0
    ))
    expect_equal(tfidf[, "s1"], expected)
    expect_equal(dimnames(tfidf), dimnames(counts))

    counts[, "s2"] <- 0
    expect_error(tfidfTransform(Matrix::drop0(counts)), "no genes")
})
