# Cepo with its own p-values ####
# Cepo shuffles the cluster labels 200 times. A gene is selected in a cluster if its
# Benjamini-Hochberg adjusted p-value is below 0.05 and its Cepo statistic is above 0. Clusters of
# fewer than 20 cells are left out.
# The datasets are made again with the seeds of the scripts 02, 03, 05 and 06. Cepo runs the shuffles
# with BiocParallel, which follows set.seed() only the first time after R is started. So a new run
# gives slightly different numbers of selected genes.
# Writes one table for every setting into raw/cepo_p_values, with one row for every cluster. A file
# that exists is not made again.

source(here::here("simulations", "functions", "settings.R"))
source(here::here("simulations", "functions", "count_model.R"))
source(here::here("simulations", "functions", "splatter_model.R"))
source(here::here("simulations", "functions", "magnitude_and_detection.R"))
source(here::here("simulations", "functions", "real_cell_types.R"))
source(here::here("simulations", "functions", "run_methods.R"))

folder <- file.path(raw_dir, "cepo_p_values")
dir.create(folder, recursive = TRUE, showWarnings = FALSE)
real_detection <- RealDetection()
parameters <- SplatterParameters()

## Selected genes of every cluster, compared with the true UEGs ####
# UEGs: a list with the true UEGs of every cluster

CepoRows <- function(obj, labels, UEGs, dataset) {
  n_cells <- table(labels)
  clusters <- names(n_cells)[n_cells >= 20]
  cells <- labels %in% clusters
  set.seed(1000 + dataset)
  x <- Cepo::Cepo(exprsMat = LayerData(obj, assay = "RNA", layer = "data")[, cells], cellTypes = make.names(labels[cells]),
                  computePvalue = 200, computeFastPvalue = TRUE, workers = 1L)
  statistic <- as.data.frame(x$stats)
  p <- as.data.frame(x$pvalues)

  rows <- list()
  for (cluster in clusters) {
    adjusted <- p.adjust(p[[make.names(cluster)]], method = "BH")
    selected <- rownames(statistic)[(adjusted < 0.05 & statistic[[make.names(cluster)]] > 0) %in% TRUE]
    rows[[cluster]] <- data.frame(Dataset = dataset, Cluster = cluster, Cells = n_cells[[cluster]], UEGs = length(UEGs[[cluster]]),
                                  Selected = length(selected), True_UEGs = sum(selected %in% UEGs[[cluster]]))
  }
  do.call(rbind, rows)
}

# Runs one setting, if its table does not exist
RunSetting <- function(name, datasets, OneDataset) {
  file <- file.path(folder, paste0(name, ".csv"))
  if (file.exists(file)) return(invisible(NULL))
  write.csv(do.call(rbind, lapply(seq_len(datasets), OneDataset)), file, row.names = FALSE)
  cat(basename(file), "\n")
}

## Count model and Splatter ####

cepo_settings <- settings[settings$DEGs != 50 & !(settings$Model == "Count model" & settings$UEGs == 0 & settings$DEGs == 500 & settings$Cells == "300") &
                            !(settings$Model == "Splatter" & settings$UEGs == 0 & settings$Cells == "50 to 750"), ]

for (i in seq_len(nrow(cepo_settings))) {
  setting <- cepo_settings[i, ]
  counts_of <- if (setting$Model == "Splatter" && setting$UEGs == 20 && setting$Cells == "300") c("all", "half") else "all"
  for (counts in counts_of) {
    RunSetting(sub("_dataset_1.rds", "", paste0(gsub(" ", "_", tolower(setting$Model)), "_", basename(RawFile(setting, 1, counts)))), setting$Datasets, function(dataset) {
      seed <- setting$Seed + 1000 * dataset
      if (setting$Model == "Count model") {
        sim <- SimulateCountModel(setting$UEGs, setting$DEGs, ClusterSizes(setting$Cells), seed, real_detection)
      } else {
        sim <- SimulateSplatter(setting$UEGs, setting$DEGs, ClusterSizes(setting$Cells), seed, parameters)
      }
      if (counts == "half") sim$counts <- FewerCounts(sim$counts, 0.5, seed + 1e5 * 0.5)
      UEGs <- split(sim$truth$Gene[sim$truth$UEG], sim$truth$Cluster[sim$truth$UEG])
      CepoRows(SeuratFromCounts(sim$counts, sim$labels, sim$clusters), sim$labels, UEGs, dataset)
    })
  }
}

## One population, clusters of Seurat ####

RunSetting("one_population", 20, function(dataset) {
  seed <- 200003 + 1000 * dataset
  obj <- SeuratFromCounts(SimulateOnePopulation(1500, seed, real_detection))
  clusters <- SeuratClusters(obj, seed)
  do.call(rbind, lapply(1:2, function(i) cbind(Labels = paste("Seurat, resolution", i), CepoRows(obj, as.character(clusters[[i]]), list(), dataset))))
})

## Simulated real cell types ####

set_files <- file.path(folder, paste0("real_cell_types_set_", names(real_sets), ".csv"))
if (!all(file.exists(set_files))) peng <- readRDS(peng_file)

for (set in names(real_sets)) {
  RunSetting(paste0("real_cell_types_set_", set), 5, function(dataset) {
    real <- peng[, as.character(peng$Celltype) %in% real_sets[[set]]]
    different_genes <- read.csv(file.path(raw_dir, "real_cell_types", sprintf("set_%s_different_genes.csv", set)))$Gene
    seed <- RealSetSeed(set, dataset)
    sim <- SimulateRealCellTypes(real, set, different_genes, seed)
    obj <- SeuratFromCounts(sim$counts, sim$labels, sim$clusters)
    clusters <- c(list(sim$labels), SeuratClusters(obj, seed))
    names(clusters) <- c("Simulated", "Seurat, resolution 1", "Seurat, resolution 2")

    UEGs_of_types <- split(sim$truth$Gene[sim$truth$UEG], sim$truth$Cluster[sim$truth$UEG])
    do.call(rbind, lapply(names(clusters), function(i) {
      labels <- as.character(clusters[[i]])
      types <- MainCellType(sim$labels, labels)
      UEGs <- setNames(UEGs_of_types[types], names(types))
      cbind(Labels = i, CepoRows(obj, labels, UEGs, dataset))
    }))
  })
}
