# Simulated real cell types ####
# Functions only. The mean and the dispersion of every gene in every cell type, and the total counts
# of the cells, come from real cells of the Peng dataset.

library(Matrix)

# CAP are pericytes. myCAF, iCAF and apCAF are fibroblasts
real_sets <- list(
  N = c("Epithelial", "T-cells", "B-cells", "Plasma", "Monocyte/Macrophage"),
  S5 = c("CAP", "myCAF", "iCAF", "Monocyte/Macrophage", "apCAF")
)

# Seed of a dataset: 8000 + 1000 x number of the dataset + number of the set
RealSetSeed <- function(set, dataset) 8000 + 1000 * dataset + match(set, names(real_sets))

## Dispersion of every gene in one cell type ####
# From the counts divided by the size factor of the cell

Dispersion <- function(counts, total) {
  size_factor <- total / mean(total)
  n <- ncol(counts)
  first <- rowMeans(counts %*% Diagonal(x = 1 / size_factor))
  second <- rowMeans(counts^2 %*% Diagonal(x = (1 / size_factor)^2))
  variance <- pmax((second - first^2) * n / (n - 1), 0)
  pmax((variance - first * mean(1 / size_factor)) / pmax(first^2, 1e-8), 1e-4)
}

WeightedMedian <- function(x, w) {
  i <- order(x)
  x[i][which(cumsum(w[i]) / sum(w) >= 0.5)[1]]
}

## One dataset ####
# real: a Seurat object with the real cells of one set. 5000 cells are simulated with the proportions
# of the real cell types, at least 150 of each.
# different_genes: genes that differ between the real cell types. 20% of the other genes get the same
# mean and dispersion in all cell types (same_genes), so for them there is no difference at all.

SimulateRealCellTypes <- function(real, set, different_genes, seed) {
  real_counts <- SeuratObject::LayerData(real, assay = "RNA", layer = "counts")
  real_labels <- as.character(real$Celltype)
  types <- real_sets[[set]]
  genes <- rownames(real_counts)

  # Of the real cells
  n_real <- as.numeric(table(factor(real_labels, levels = types)))
  total <- colSums(real_counts)
  means <- sapply(types, function(i) rowMeans(real_counts[, real_labels == i]))
  share <- sweep(means, 2, sapply(types, function(i) mean(total[real_labels == i])), "/")
  dispersion <- sapply(types, function(i) Dispersion(real_counts[, real_labels == i], total[real_labels == i]))

  # Genes without a difference
  set.seed(seed)
  other_genes <- setdiff(genes, different_genes)
  same_genes <- sample(other_genes, round(0.2 * length(other_genes)))
  same <- genes %in% same_genes
  same_share <- rowMeans(real_counts) / mean(total)
  same_dispersion <- apply(dispersion, 1, WeightedMedian, w = n_real)

  # Counts
  labels <- rep(types, times = pmax(round(n_real * (5000 / sum(n_real))), 150))
  total_sim <- sample(total, length(labels), replace = TRUE)
  cells <- values <- vector("list", length(genes))
  for (g in seq_along(genes)) {
    if (same[g]) {
      x <- rnbinom(length(labels), mu = same_share[g] * total_sim, size = 1 / same_dispersion[g])
    } else {
      x <- rnbinom(length(labels), mu = share[g, labels] * total_sim, size = 1 / dispersion[g, labels])
    }
    cells[[g]] <- which(x > 0)
    values[[g]] <- x[x > 0]
  }
  counts <- sparseMatrix(i = rep(seq_along(genes), lengths(cells)), j = unlist(cells), x = unlist(values),
                         dims = c(length(genes), length(labels)), dimnames = list(genes, paste0("Cell", seq_along(labels))))

  # True detection probability: the mean over 500 quantiles of the total counts
  totals <- quantile(total, probs = (seq_len(500) - 0.5) / 500, names = FALSE)
  Detection <- function(share, dispersion) 1 - rowMeans((1 + outer(share, totals) * dispersion)^(-1 / dispersion))
  detection <- sapply(types, function(i) Detection(share[, i], dispersion[, i]))
  detection[same, ] <- Detection(same_share[same], same_dispersion[same])

  # The truth, one row for every gene in every cell type
  true_u <- detection
  for (i in types) true_u[, i] <- detection[, i] - do.call(pmax, as.data.frame(detection[, types != i]))
  truth <- data.frame(Gene = rep(genes, length(types)), Cluster = rep(types, each = length(genes)), TrueU = c(true_u))
  truth$UEG <- truth$TrueU > 0.2

  list(counts = counts, labels = labels, clusters = types, truth = truth, same_genes = same_genes)
}
