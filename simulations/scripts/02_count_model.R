# Count model: simulate and run all methods ####
# Writes one file for every dataset into raw/count_model. A file that exists is not made again.

source(here::here("simulations", "functions", "settings.R"))
source(here::here("simulations", "functions", "count_model.R"))
source(here::here("simulations", "functions", "run_methods.R"))

real_detection <- RealDetection()
dir.create(file.path(raw_dir, "count_model"), recursive = TRUE, showWarnings = FALSE)

count_settings <- settings[settings$Model == "Count model", ]
for (i in seq_len(nrow(count_settings))) {
  setting <- count_settings[i, ]
  for (dataset in seq_len(setting$Datasets)) {
    file <- RawFile(setting, dataset)
    if (file.exists(file)) next

    sim <- SimulateCountModel(setting$UEGs, setting$DEGs, ClusterSizes(setting$Cells), setting$Seed + 1000 * dataset, real_detection)
    result <- RunMethods(SeuratFromCounts(sim$counts, sim$labels, sim$clusters), cosg = TRUE, cepo = TRUE)
    saveRDS(merge(sim$truth, result, by = c("Gene", "Cluster")), file)
    cat(basename(file), "\n")
  }
}
