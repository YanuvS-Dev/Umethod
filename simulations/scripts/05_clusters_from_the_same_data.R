# Clusters that Seurat finds in the same data ####
# 20 datasets of each kind, 2000 genes and 1500 cells:
#   one population     no cell types, so every selected gene is a false one
#   five cell types    300 cells of each, 30% of the genes differ (magnitude_and_detection.R). They are
#                      tested with the simulated labels and with the clusters of Seurat
# Writes one file for every dataset into raw/one_population and raw/five_cell_types. A file that
# exists is not made again.

source(here::here("simulations", "functions", "settings.R"))
source(here::here("simulations", "functions", "count_model.R"))
source(here::here("simulations", "functions", "magnitude_and_detection.R"))
source(here::here("simulations", "functions", "run_methods.R"))

real_detection <- RealDetection()
dir.create(file.path(raw_dir, "one_population"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(raw_dir, "five_cell_types"), recursive = TRUE, showWarnings = FALSE)

# Runs all methods with the clusters of Seurat, resolution 1 and 2
RunWithSeuratClusters <- function(obj, seed) {
  clusters <- SeuratClusters(obj, seed)
  out <- list()
  for (resolution in 1:2) {
    if (nlevels(clusters[[resolution]]) < 2) next
    obj$Celltype <- clusters[[resolution]]
    out[[resolution]] <- cbind(Labels = paste("Seurat, resolution", resolution), RunMethods(obj))
  }
  do.call(rbind, out)
}

for (dataset in 1:20) {

  ## One population ####
  file <- file.path(raw_dir, "one_population", sprintf("dataset_%d.rds", dataset))
  if (!file.exists(file)) {
    seed <- 200003 + 1000 * dataset
    counts <- SimulateOnePopulation(1500, seed, real_detection)
    saveRDS(RunWithSeuratClusters(SeuratFromCounts(counts), seed), file)
    cat("one population", dataset, "\n")
  }

  ## Five cell types ####
  file <- file.path(raw_dir, "five_cell_types", sprintf("dataset_%d.rds", dataset))
  if (!file.exists(file)) {
    seed <- 200001 + 1000 * dataset
    sim <- SimulateKinds(0.30, 0.5, 0.95, seed, real_detection)
    obj <- SeuratFromCounts(sim$counts, sim$labels, sim$clusters)
    result <- rbind(cbind(Labels = "Simulated", RunMethods(obj)), RunWithSeuratClusters(obj, seed))

    # Genes without any difference, and expressed by at least 1% of the cells
    result$No_difference <- result$Gene %in% sim$genes$Gene[sim$genes$Kind == "none"]
    result$Expressed <- Matrix::rowMeans(sim$counts > 0)[result$Gene] >= 0.01
    saveRDS(result, file)
    cat("five cell types", dataset, "\n")
  }
}
