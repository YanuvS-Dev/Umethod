# p-values of genes without a difference ####
# For these genes a p-value below 0.05 is a false one, so the expected percentage is 5 or less.
# Reads the files of the scripts 02, 05 and 06 in raw/.
# Writes results/p_values_by_detection.csv and results/p_values_labels_and_clusters.csv.

source(here::here("simulations", "functions", "settings.R"))
source(here::here("simulations", "functions", "tables.R"))

tests <- c("z-score test" = "z_p", "PairMax" = "PairMax_p", "Wilcoxon test" = "Wilcoxon_p")
Below <- function(p) 100 * mean(p < 0.05, na.rm = TRUE)

## By detection probability ####
# Count model without any difference between the five clusters. The genes of a dataset are split into
# three equal groups by their detection probability

setting <- settings[settings$Model == "Count model" & settings$UEGs == 0 & settings$DEGs == 0, ]
x <- do.call(rbind, lapply(seq_len(setting$Datasets), function(dataset) {
  x <- readRDS(RawFile(setting, dataset))
  thirds <- quantile(x$Detection, c(1 / 3, 2 / 3))
  x$Group <- cut(x$Detection, c(-Inf, thirds, Inf), labels = c("lowest third", "middle third", "highest third"))
  x[, c("Group", tests)]
}))

out <- list()
for (test in c("z-score test", "PairMax")) {
  p <- x[[tests[[test]]]]
  out[[test]] <- data.frame(Test = test, Detection_probability = c(levels(x$Group), "all genes"), p_values = c(table(x$Group), nrow(x)),
                            Below_0.05_pct = c(tapply(p, x$Group, Below), Below(p)))
}
out <- do.call(rbind, out)
WriteTable(out, "p_values_by_detection.csv")
print(out, digits = 3, row.names = FALSE)

## With the simulated labels, and with the clusters that Seurat finds in the same data ####
# Only genes that at least 1% of the cells express

simulations <- list(
  "Five cell types" = file.path(raw_dir, "five_cell_types", sprintf("dataset_%d.rds", 1:20)),
  "Real cell types, set N" = file.path(raw_dir, "real_cell_types", sprintf("set_N_dataset_%d.rds", 1:5)),
  "Real cell types, set S5" = file.path(raw_dir, "real_cell_types", sprintf("set_S5_dataset_%d.rds", 1:5))
)
out <- list()
for (simulation in names(simulations)) {
  x <- do.call(rbind, lapply(simulations[[simulation]], function(file) {
    x <- readRDS(file)
    x[x$No_difference & x$Expressed, c("Labels", tests)]
  }))
  for (labels in unique(x$Labels)) {
    for (test in names(tests)) {
      p <- x[x$Labels == labels, tests[[test]]]
      out[[length(out) + 1]] <- data.frame(Simulation = simulation, Labels = labels, Test = test, p_values = length(p), Below_0.05_pct = Below(p))
    }
  }
}
out <- do.call(rbind, out)
WriteTable(out, "p_values_labels_and_clusters.csv")
print(out, digits = 3, row.names = FALSE)
