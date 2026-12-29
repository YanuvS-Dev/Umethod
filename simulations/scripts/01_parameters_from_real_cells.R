# Parameters from real cells ####
# From the pancreatic cancer dataset of Peng et al. (functions/settings.R says where the file is).
# Writes parameters/peng_detection_probabilities.csv (count model) and
# parameters/splatter_parameters.csv (Splatter). Both files are in the repository, so this script is
# not needed for the simulations.

library(Seurat)
library(splatter)

source(here::here("simulations", "functions", "settings.R"))
dir.create(parameters_dir, showWarnings = FALSE)

peng <- readRDS(peng_file)
counts <- LayerData(peng, assay = "RNA", layer = "counts")

## Count model: the share of all cells that express each gene ####

detection <- Matrix::rowMeans(counts > 0)
write.csv(data.frame(Gene = names(detection), Detection = detection),
          file.path(parameters_dir, "peng_detection_probabilities.csv"), row.names = FALSE)

## Splatter: 3000 cells of the stroma ####
# Fibroblasts and endothelial cells

stroma <- c("iCAF", "myCAF", "apCAF", "CAF else", "Endothelial")
print(table(peng$Celltype)[stroma])

set.seed(5001)
cells <- sample(colnames(peng)[peng$Celltype %in% stroma], 3000)
stroma_counts <- counts[, colnames(peng) %in% cells]
parameters <- splatEstimate(as.matrix(stroma_counts[Matrix::rowSums(stroma_counts) > 0, ]))

used <- c("nGenes", "mean.shape", "mean.rate", "lib.loc", "lib.scale", "out.prob", "out.facLoc", "out.facScale", "bcv.common", "bcv.df")
values <- sapply(used, function(i) slot(parameters, i))
write.csv(data.frame(Parameter = used, Value = sprintf("%.17g", values)),
          file.path(parameters_dir, "splatter_parameters.csv"), row.names = FALSE, quote = FALSE)
