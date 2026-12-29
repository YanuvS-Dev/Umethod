# Splatter: simulate and run all methods ####
# Two settings (0 and 20 UEGs, 500 DEGs, 300 cells) are also run with half and with a quarter of the
# counts. Writes one file for every dataset into raw/splatter. A file that exists is not made again.

source(here::here("simulations", "functions", "settings.R"))
source(here::here("simulations", "functions", "splatter_model.R"))
source(here::here("simulations", "functions", "run_methods.R"))

parameters <- SplatterParameters()
dir.create(file.path(raw_dir, "splatter"), recursive = TRUE, showWarnings = FALSE)

splatter_settings <- settings[settings$Model == "Splatter", ]
for (i in seq_len(nrow(splatter_settings))) {
  setting <- splatter_settings[i, ]
  shares <- c(all = 1)
  if (setting$UEGs %in% c(0, 20) && setting$DEGs == 500 && setting$Cells == "300") shares <- c(all = 1, half = 0.5, quarter = 0.25)

  for (dataset in seq_len(setting$Datasets)) {
    files <- sapply(names(shares), function(counts) RawFile(setting, dataset, counts))
    if (all(file.exists(files))) next

    seed <- setting$Seed + 1000 * dataset
    sim <- SimulateSplatter(setting$UEGs, setting$DEGs, ClusterSizes(setting$Cells), seed, parameters)
    for (counts in names(shares)) {
      if (file.exists(files[[counts]])) next
      x <- if (counts == "all") sim$counts else FewerCounts(sim$counts, shares[[counts]], seed + 1e5 * shares[[counts]])
      result <- RunMethods(SeuratFromCounts(x, sim$labels, sim$clusters), cosg = TRUE, cepo = TRUE)
      result <- merge(sim$truth, result, by = c("Gene", "Cluster"))
      saveRDS(result[!result$LeftOut, names(result) != "LeftOut"], files[[counts]])
      cat(basename(files[[counts]]), "\n")
    }
  }
}
