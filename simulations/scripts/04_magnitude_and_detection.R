# Genes that differ in detection, in magnitude, or in both ####
# 2000 genes, five clusters of 300 cells, 10 datasets for every setting.
# Writes results/magnitude_and_detection.csv: the percentage of the genes of every kind that were
# selected in their cluster, by U > 0.2 and by the Wilcoxon test (Benjamini-Hochberg adjusted p-value
# below 0.05).

source(here::here("simulations", "functions", "settings.R"))
source(here::here("simulations", "functions", "count_model.R"))
source(here::here("simulations", "functions", "magnitude_and_detection.R"))
source(here::here("simulations", "functions", "run_methods.R"))
source(here::here("simulations", "functions", "tables.R"))

real_detection <- RealDetection()

# The seed of a dataset is Seed + 1000 x number of the dataset
kind_settings <- data.frame(
  Share_different = c(0.05, 0.30, 0.45, 0.15),
  Largest_difference = c(0.5, 0.5, 0.5, 0.7),
  Highest_p = c(0.95, 0.95, 0.95, 0.98),
  Seed = c(100007, 100007, 100006, 100008)
)

rows <- list()
for (i in seq_len(nrow(kind_settings))) {
  setting <- kind_settings[i, ]
  for (dataset in 1:10) {
    sim <- SimulateKinds(setting$Share_different, setting$Largest_difference, setting$Highest_p, setting$Seed + 1000 * dataset, real_detection)
    result <- RunMethods(SeuratFromCounts(sim$counts, sim$labels, sim$clusters))

    # Every gene in the cluster (or the two clusters) where it is different
    genes <- sim$genes[sim$genes$Kind != "none", ]
    genes <- rbind(genes, transform(genes[!is.na(genes$Cluster2), ], Cluster = Cluster2))
    x <- merge(genes[, c("Gene", "Cluster", "Kind")], result, by = c("Gene", "Cluster"))
    rows[[length(rows) + 1]] <- cbind(setting[, 1:2], x[, c("Kind", "Uscore", "Wilcoxon_p_BH")])
  }
}
rows <- do.call(rbind, rows)
rows$Kind <- factor(rows$Kind, levels = kinds)
rows$By_U <- rows$Uscore > 0.2
rows$By_Wilcoxon <- (rows$Wilcoxon_p_BH < 0.05) %in% TRUE

out <- aggregate(cbind(Genes = Uscore, U_above_0.2_pct = By_U, Wilcoxon_pct = By_Wilcoxon) ~ Kind + Largest_difference + Share_different, rows, function(x) 100 * mean(x))
out$Genes <- aggregate(Uscore ~ Kind + Largest_difference + Share_different, rows, length)$Uscore
out <- data.frame(Genes_that_differ_pct = 100 * out$Share_different, Largest_detection_difference = out$Largest_difference,
                  out[, c("Kind", "Genes", "U_above_0.2_pct", "Wilcoxon_pct")])
WriteTable(out, "magnitude_and_detection.csv")
print(out, digits = 3)
