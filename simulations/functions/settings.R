# Folders and settings of the simulations ####

raw_dir <- here::here("simulations", "raw")
results_dir <- here::here("simulations", "results")
parameters_dir <- here::here("simulations", "parameters")

# The pancreatic cancer dataset of Peng et al., a Seurat object with the cell types in Celltype.
# Only the scripts 01, 06 and 07 need it.
peng_file <- here::here("simulations", "raw", "Pengscobject.rds")

# Other folders can be given in simulations/my_paths.R, which git ignores
if (file.exists(here::here("simulations", "my_paths.R"))) source(here::here("simulations", "my_paths.R"))

## Count model and Splatter ####
# Five clusters. UEGs and DEGs are numbers per cluster, and the UEGs are a part of the DEGs.
# The seed of a dataset is Seed + 1000 x number of the dataset.

settings <- data.frame(
  Model = rep(c("Count model", "Splatter"), each = 9),
  UEGs = c(0, 0, 0, 5, 5, 20, 20, 0, 20),
  DEGs = c(0, 50, 500, 50, 500, 50, 500, 500, 500),
  Cells = c(rep("300", 7), rep("50 to 750", 2)),
  Datasets = c(rep(20, 8), 60, rep(20, 9)),
  Seed = c(3001, 3003, 3006, 3008, 3011, 3017, 3020, 4006, 4020, 7001:7009)
)

ClusterSizes <- function(cells) if (cells == "300") rep(300, 5) else c(50, 100, 200, 400, 750)

# File of one simulated dataset. counts: "all", "half" or "quarter"
RawFile <- function(setting, dataset, counts = "all") {
  folder <- c("Count model" = "count_model", "Splatter" = "splatter")[[setting$Model]]
  name <- sprintf("%d_UEGs_%d_DEGs_%s_cells", setting$UEGs, setting$DEGs, gsub(" ", "_", setting$Cells))
  if (counts != "all") name <- paste0(name, "_", counts, "_counts")
  file.path(raw_dir, folder, sprintf("%s_dataset_%d.rds", name, dataset))
}
