# geneSetSimplifyR 0.99.1

Changes after the Bioconductor review.

* Arguments use camelCase throughout (e.g. `getGeneSets(pathwayNames,
  geneIdType)`, `parsePairedGSEA(cutoffExp, cutoffSplicing)`), the `gsList`
  argument is `x` in every function, and the plain list of gene sets is
  `geneSets`.
* Gene-set membership is stored as a sparse matrix, and the SNN graph is no
  longer made dense, which halves peak memory for typical inputs.
* The input is sorted in `initializeList()`, so the clusters do not depend on
  the order of the gene sets.
* `clusterGeneSets()` warns when the selected resolution is at the edge of
  the tested grid. `?clusterGeneSets` explains the silhouette score and how
  the default parameters were chosen.
* `geneSetsDF` accepts a `description` column, used for the labels of gene
  sets named by ID. Hyphenated terms are kept together in labels, and
  `stopWords` holds only generic words.
* New `parseClusterProfiler()` for `enrichResult` and `gseaResult` objects,
  and `GSEABase::GeneSetCollection` input.
* New accessors: `getResolutions()`, `silhouetteScores()`, `getEmbedding()`
  and `getMembership()`. `gsList` has a validity method, and `show()` lists
  the tested resolutions.
* The vignette has a workflow schematic, larger figures, and a section on
  using the results with other Bioconductor packages.

# geneSetSimplifyR 0.99.0

* First version submitted to Bioconductor.
* `geneSetSimplifyR()` clusters and labels enriched gene sets in one call. The
  steps are also available on their own: `initializeList()`,
  `clusterGeneSets()` and `labelClusters()`. Clustering needs more than 50
  gene sets.
* Gene sets are clustered with the Louvain algorithm on a shared nearest
  neighbor (SNN) graph built from their gene membership. `getSNN()`,
  `snnToIgraph()` and `snnToMatrix()` give the graph for use with other
  tools.
* Clusters are labeled with the two-word phrase that best describes their
  gene-set names. Words in `stopWords` are ignored, and
  `labelClusters(removeFirstWord =)` drops author names or database prefixes.
* Several resolutions are clustered at once and the one with the highest
  silhouette score is used by default. Change it with `updateResolution()`
  and rename clusters with `updateClusterLabels()`.
* Plots: `plotBarchart()`, `plotUMAP()`, `plotEnrichments()`, `plotHeatmap()`,
  `plotViolin()`, `plotProportions()`, `plotDendrogram()`, `plotClustree()`
  and `plotClusterLabels()`. `extractTable()` returns the results as a table.
* `parseFgsea()` (GSEA and ORA results) and `parsePairedGSEA()` turn
  enrichment results into input for `geneSetSimplifyR()`. `getGeneSets()`
  fetches MSigDB gene sets, and gene sets can also be given as the path to a
  GMT file.
* Example data: `exampleGeneSets`, `exampleEnrichment` and `exampleGsList`.
