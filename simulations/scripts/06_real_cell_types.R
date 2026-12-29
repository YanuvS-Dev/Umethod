# Simulated real cell types: simulate and run all methods ####
# Five datasets of each of the two sets in functions/real_cell_types.R, tested with the simulated
# labels and with the clusters that Seurat finds in the same data. Needs the Peng dataset.
# Writes one file for every dataset into raw/real_cell_types. A file that exists is not made again.

source(here::here("simulations", "functions", "settings.R"))
source(here::here("simulations", "functions", "real_cell_types.R"))
source(here::here("simulations", "functions", "run_methods.R"))

folder <- file.path(raw_dir, "real_cell_types")
dir.create(folder, recursive = TRUE, showWarnings = FALSE)
peng <- readRDS(peng_file)

for (set in names(real_sets)) {
  real <- peng[, as.character(peng$Celltype) %in% real_sets[[set]]]
  real$Celltype <- factor(as.character(real$Celltype))

  # The genes that differ between the real cell types: U > 0.2, or a Bonferroni adjusted Wilcoxon
  # p-value below 0.05 and a log2 fold change above 0.25
  genes_file <- file.path(folder, sprintf("set_%s_different_genes.csv", set))
  if (!file.exists(genes_file)) {
    x <- RunMethods(real)
    different <- x$Uscore > 0.2 | (x$Wilcoxon_p_Bonferroni < 0.05 & x$log2FC > 0.25) %in% TRUE
    write.csv(data.frame(Gene = unique(x$Gene[different])), genes_file, row.names = FALSE)
  }
  different_genes <- read.csv(genes_file)$Gene

  for (dataset in 1:5) {
    file <- file.path(folder, sprintf("set_%s_dataset_%d.rds", set, dataset))
    if (file.exists(file)) next

    seed <- RealSetSeed(set, dataset)
    sim <- SimulateRealCellTypes(real, set, different_genes, seed)
    obj <- SeuratFromCounts(sim$counts, sim$labels, sim$clusters)
    clusters <- c(list(factor(sim$labels, levels = sim$clusters)), SeuratClusters(obj, seed))
    names(clusters) <- c("Simulated", "Seurat, resolution 1", "Seurat, resolution 2")

    result <- list()
    for (labels in names(clusters)) {
      obj$Celltype <- clusters[[labels]]
      x <- RunMethods(obj, cosg = TRUE)

      # The true UEGs of a cluster are the UEGs of the cell type that most of its cells come from
      types <- if (labels == "Simulated") setNames(sim$clusters, sim$clusters) else MainCellType(sim$labels, clusters[[labels]])
      x$Main_cell_type <- unname(types[x$Cluster])
      x$Shares_a_cell_type <- x$Main_cell_type %in% types[duplicated(types)]
      x$TrueU <- sim$truth$TrueU[match(paste(x$Gene, x$Main_cell_type), paste(sim$truth$Gene, sim$truth$Cluster))]
      result[[labels]] <- cbind(Labels = labels, x)
    }
    result <- do.call(rbind, result)

    # Genes without any difference, and expressed by at least 1% of the cells
    result$No_difference <- result$Gene %in% sim$same_genes
    result$Expressed <- Matrix::rowMeans(sim$counts > 0)[result$Gene] >= 0.01
    saveRDS(result, file)
    cat(basename(file), "\n")
  }
}
