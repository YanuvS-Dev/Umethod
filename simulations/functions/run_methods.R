# U-score, p-values and scores of the compared methods ####
# Functions only

library(Seurat)
library(Umethod)

## Seurat object of a simulated dataset ####

SeuratFromCounts <- function(counts, labels = NULL, clusters = unique(labels)) {
  obj <- CreateSeuratObject(counts = counts)
  if (!is.null(labels)) obj$Celltype <- factor(labels, levels = clusters)
  NormalizeData(obj, verbose = FALSE)
}

## Clusters that Seurat finds in the same data, resolution 1 and 2 ####
# 10% of the genes are used as variable features, because the default of 2000 would be all genes of
# a dataset with 2000 genes

SeuratClusters <- function(obj, seed) {
  n_features <- round(0.1 * nrow(obj))
  set.seed(seed)
  obj <- FindVariableFeatures(obj, nfeatures = n_features, verbose = FALSE)
  obj <- ScaleData(obj, verbose = FALSE)
  obj <- RunPCA(obj, npcs = 20, verbose = FALSE)
  obj <- FindNeighbors(obj, dims = 1:20, verbose = FALSE)
  clusters <- list()
  for (resolution in 1:2) {
    x <- FindClusters(obj, resolution = resolution, verbose = FALSE)
    clusters[[resolution]] <- factor(paste0("Seurat", x$seurat_clusters))
  }
  clusters
}

# The simulated cell type that most cells of a cluster come from
MainCellType <- function(labels, clusters) {
  n <- table(clusters, labels)
  setNames(colnames(n)[apply(n, 1, which.max)], rownames(n))
}

## P_in, P_out and U-score of all genes, also below 0 ####

AllUscores <- function(detected, labels, clusters) {
  P_in <- sapply(clusters, function(i) Matrix::rowMeans(detected[, labels == i, drop = FALSE]))
  P_out <- P_in
  for (k in seq_along(clusters)) P_out[, k] <- do.call(pmax, as.data.frame(P_in[, -k, drop = FALSE]))
  data.frame(Gene = rep(rownames(detected), length(clusters)), Cluster = rep(clusters, each = nrow(detected)),
             Uscore = c(P_in - P_out), P_in = c(P_in), P_out = c(P_out))
}

## PairMax ####
# One sided test of two proportions against every other cluster, and the largest of these p-values.
# The same test is FindUniqueMarkers(test = "PairMax") in the package

TwoProportions <- function(x1, n1, x2, n2) {
  pooled <- (x1 + x2) / (n1 + n2)
  z <- (x1 / n1 - x2 / n2) / sqrt(pooled * (1 - pooled) * (1 / n1 + 1 / n2))
  # The p-value is 1 if no cell or every cell of the two clusters expresses the gene
  ifelse(is.na(z), 1, 1 - pnorm(z))
}

PairMax <- function(detected, labels, clusters) {
  x <- sapply(clusters, function(i) Matrix::rowSums(detected[, labels == i, drop = FALSE]))
  n <- as.numeric(table(factor(labels, levels = clusters)))
  p <- matrix(0, nrow(x), ncol(x))
  for (k in seq_along(clusters)) {
    for (j in setdiff(seq_along(clusters), k)) p[, k] <- pmax(p[, k], TwoProportions(x[, k], n[k], x[, j], n[j]))
  }
  p
}

## All methods ####
# obj$Celltype has the labels. One row for every gene in every cluster. The p-values of the Wilcoxon
# test are one sided. BH is Benjamini-Hochberg within each cluster.

RunMethods <- function(obj, cosg = FALSE, cepo = FALSE) {
  labels <- as.character(obj$Celltype)
  clusters <- sort(unique(labels))
  detected <- (LayerData(obj, assay = "RNA", layer = "counts") > 0) * 1
  out <- AllUscores(detected, labels, clusters)
  key <- paste(out$Gene, out$Cluster)
  AdjustBH <- function(p) ave(p, out$Cluster, FUN = function(i) p.adjust(i, method = "BH"))

  # z-score test. FindUniqueMarkers() does not return genes with a p-value of 1
  for (method in c("none", "BH")) {
    x <- FindUniqueMarkers(obj = obj, group_by = "Celltype", n = 1, method = method)$gene_list_long
    column <- c(none = "z_p", BH = "z_p_BH")[[method]]
    out[[column]] <- x[[c(none = "p.value", BH = "adj.p.value")[[method]]]][match(key, paste(x$Gene, x$Cluster))]
    out[[column]][is.na(out[[column]])] <- 1
  }

  out$PairMax_p <- c(PairMax(detected, labels, clusters))
  out$PairMax_p_BH <- AdjustBH(out$PairMax_p)

  # Wilcoxon test, all genes
  x <- FindAllMarkers(obj, assay = "RNA", group.by = "Celltype", only.pos = FALSE, test.use = "wilcox",
                      logfc.threshold = 0, min.pct = 0, return.thresh = Inf)
  x <- x[match(key, paste(x$gene, x$cluster)), ]
  out$log2FC <- x$avg_log2FC
  out$pct.1 <- x$pct.1
  out$pct.2 <- x$pct.2
  out$Wilcoxon_p <- ifelse(x$avg_log2FC > 0, x$p_val / 2, 1 - x$p_val / 2)
  out$Wilcoxon_p_BH <- AdjustBH(out$Wilcoxon_p)
  out$Wilcoxon_p_Bonferroni <- pmin(1, 2 * out$Wilcoxon_p * nrow(obj))

  if (cosg) {
    Idents(obj) <- "Celltype"
    x <- COSG::cosg(obj, groups = "all", assay = "RNA", layer = "data", mu = 1, n_genes_user = nrow(obj))
    out$COSG <- NA_real_
    for (cluster in clusters) out$COSG[out$Cluster == cluster] <- x$scores[[cluster]][match(rownames(obj), x$names[[cluster]])]
  }

  if (cepo) {
    x <- Cepo::Cepo(exprsMat = LayerData(obj, assay = "RNA", layer = "data"), cellTypes = labels)$stats
    out$Cepo <- NA_real_
    for (cluster in clusters) out$Cepo[out$Cluster == cluster] <- x[match(rownames(obj), rownames(x)), cluster]
  }
  out[order(out$Gene, out$Cluster), ]
}
