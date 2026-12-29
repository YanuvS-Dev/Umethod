# FDR, power, AUROC and lists of 20 genes ####
# Reads the files of the scripts 02, 03, 05, 06 and 07 in raw/.
# Writes results/fdr_and_power.csv, supplementary_table5.csv, count_depth.csv, lists_of_20_genes.csv
# and auroc.csv.

source(here::here("simulations", "functions", "settings.R"))
source(here::here("simulations", "functions", "tables.R"))

## Count model and Splatter ####

selected <- top_20 <- auroc <- new_markers <- list()

for (i in seq_len(nrow(settings))) {
  setting <- settings[i, ]
  for (counts in c("all", "half", "quarter")) {
    if (!file.exists(RawFile(setting, 1, counts))) next
    for (dataset in seq_len(setting$Datasets)) {
      x <- readRDS(RawFile(setting, dataset, counts))
      about <- data.frame(Simulation = setting$Model, UEGs_per_cluster = setting$UEGs, DEGs_per_cluster = setting$DEGs, Counts = counts)

      for (cluster in unique(x$Cluster)) {
        genes <- x[x$Cluster == cluster, ]
        cells <- ClusterSizes(setting$Cells)[as.integer(sub("Cluster", "", cluster))]
        info <- cbind(about, Cells_in_cluster = as.character(cells), Design = setting$Cells)

        # COSG has no cutoff, it gives as many genes as there are true UEGs
        passed <- lapply(rules, function(rule) rule(genes) %in% TRUE)
        if (setting$UEGs > 0) passed$COSG <- TopGenes(genes$COSG, setting$UEGs)
        for (method in names(passed)) {
          s <- passed[[method]]
          selected[[length(selected) + 1]] <- cbind(info, data.frame(Method = method, UEGs = sum(genes$UEG), Selected = sum(s), True_UEGs = sum(s & genes$UEG),
                                                                     Other_DEGs = sum(s & genes$DEG & !genes$UEG)))
        }

        if (setting$UEGs == 20 && setting$DEGs == 500 && setting$Cells == "300" && counts == "all") {
          top <- list(
            "U-score" = TopGenes(genes$Uscore, 20),
            "Wilcoxon workflow, by log2 fold change" = TopGenes(genes$log2FC, 20, PassWorkflow(genes)),
            "Wilcoxon, default filters of Seurat, by log2 fold change" = TopGenes(genes$log2FC, 20, PassSeuratDefault(genes)),
            "COSG" = TopGenes(genes$COSG, 20),
            "Cepo" = TopGenes(genes$Cepo, 20)
          )
          for (method in names(top)) {
            top_20[[length(top_20) + 1]] <- data.frame(Simulation = setting$Model, Method = method, UEGs = 20, Selected = sum(top[[method]]), True_UEGs = sum(top[[method]] & genes$UEG))
          }
        }

        if (setting$UEGs > 0) {
          scores <- list(
            "U-score" = genes$Uscore,
            "PairMax p-value" = ScoreFromP(genes$PairMax_p, genes$Uscore),
            "Wilcoxon p-value" = ScoreFromP(genes$Wilcoxon_p, genes$log2FC),
            "Wilcoxon log2 fold change" = genes$log2FC,
            "COSG" = genes$COSG,
            "Cepo" = genes$Cepo
          )
          auroc[[length(auroc) + 1]] <- cbind(info, Method = names(scores), AUROC = sapply(scores, AUROC, UEG = genes$UEG))
        }
      }

      # Markers with fewer counts that are not markers with all counts
      if (counts != "all") {
        full <- readRDS(RawFile(setting, dataset))
        stopifnot(identical(full$Gene, x$Gene), identical(full$Cluster, x$Cluster))
        new_markers[[length(new_markers) + 1]] <- cbind(about, Markers = sum(x$Uscore > 0.2), New = sum(x$Uscore > 0.2 & !(full$Uscore > 0.2)))
      }
    }
  }
}
selected <- do.call(rbind, selected)
auroc <- do.call(rbind, auroc)

# In the design with clusters of 50 to 750 cells: every size, and all sizes together
AddAllSizes <- function(x) {
  all_sizes <- x[x$Design != "300", ]
  all_sizes$Cells_in_cluster <- all_sizes$Design
  rbind(x, all_sizes)
}
by <- c("Simulation", "UEGs_per_cluster", "DEGs_per_cluster", "Cells_in_cluster", "Counts", "Method")
selected <- AddAllSizes(selected)
models <- MeanOverClusters(selected, by)

# Percentage of the DEGs that are not UEGs that were selected, and of the selected genes that are not DEGs
key <- do.call(paste, selected[by])
other_DEGs <- tapply(selected$Other_DEGs, key, mean)[do.call(paste, models[by])]
models$Other_DEGs_selected_pct <- as.vector(100 * other_DEGs / (models$DEGs_per_cluster - models$UEGs_per_cluster))
models$Selected_without_difference_pct <- as.vector(100 * (models$Selected - models$True_UEGs - other_DEGs) / models$Selected)
models <- cbind(models[1:5], Labels = "Simulated", Compared_clusters = "all", models[-(1:5)])

## Simulated real cell types ####

real <- list()
for (set in c("N", "S5")) {
  for (dataset in 1:5) {
    x <- readRDS(file.path(raw_dir, "real_cell_types", sprintf("set_%s_dataset_%d.rds", set, dataset)))
    for (i in split(seq_len(nrow(x)), paste(x$Labels, x$Cluster))) {
      genes <- x[i, ]
      passed <- lapply(rules[c("U > 0.2", "U > 0.2 and PairMax", "U > 0.2 and z-score test", "Wilcoxon workflow")], function(rule) rule(genes) %in% TRUE)
      # COSG gives as many genes as U > 0.2 in the same cluster
      passed$COSG <- TopGenes(genes$COSG, sum(passed[["U > 0.2"]]))
      for (method in names(passed)) {
        real[[length(real) + 1]] <- data.frame(Simulation = paste("Real cell types, set", set), Labels = genes$Labels[1], Shares_a_cell_type = genes$Shares_a_cell_type[1],
                                               Method = method, UEGs = sum(genes$TrueU > 0.2), Selected = sum(passed[[method]]), True_UEGs = sum(passed[[method]] & genes$TrueU > 0.2))
      }
    }
  }
}
real <- do.call(rbind, real)

# All clusters, and separately the clusters that share a cell type with another cluster
real$Compared_clusters <- "all"
split_types <- real[real$Labels != "Simulated", ]
split_types$Compared_clusters <- ifelse(split_types$Shares_a_cell_type, "share a cell type", "do not share a cell type")
real <- MeanOverClusters(rbind(real, split_types), c("Simulation", "Labels", "Compared_clusters", "Method"))

## One population, every selected gene is a false one ####

one <- list()
for (dataset in 1:20) {
  x <- readRDS(file.path(raw_dir, "one_population", sprintf("dataset_%d.rds", dataset)))
  for (method in c("U > 0.2", "U > 0.2 and PairMax", "U > 0.2 and z-score test", "Wilcoxon workflow")) {
    n <- tapply(rules[[method]](x) %in% TRUE, paste(x$Labels, x$Cluster, sep = "|"), sum)
    one[[length(one) + 1]] <- data.frame(Simulation = "One population", Labels = sub("\\|.*", "", names(n)), Compared_clusters = "all", Method = method, UEGs = 0, Selected = as.vector(n), True_UEGs = 0)
  }
}
one <- MeanOverClusters(do.call(rbind, one), c("Simulation", "Labels", "Compared_clusters", "Method"))

## Cepo, from its own p-values ####

cepo <- list()
for (file in list.files(file.path(raw_dir, "cepo_p_values"), full.names = TRUE)) {
  x <- read.csv(file)
  name <- sub(".csv", "", basename(file), fixed = TRUE)
  if (grepl("^(count_model|splatter)", name)) {
    number <- as.numeric(regmatches(name, gregexpr("[0-9]+", name))[[1]])
    x <- data.frame(Simulation = if (grepl("^count", name)) "Count model" else "Splatter", UEGs_per_cluster = number[1], DEGs_per_cluster = number[2],
                    Counts = if (grepl("half", name)) "half" else "all", Design = if (grepl("50_to_750", name)) "50 to 750" else "300", Method = "Cepo", x)
    x$Cells_in_cluster <- as.character(ClusterSizes(x$Design[1])[as.integer(sub("Cluster", "", x$Cluster))])
    cepo[[name]] <- cbind(MeanOverClusters(AddAllSizes(x), by), Labels = "Simulated", Compared_clusters = "all")
  } else {
    x$Simulation <- if (name == "one_population") "One population" else sub("real_cell_types_set_", "Real cell types, set ", name)
    cepo[[name]] <- MeanOverClusters(cbind(x, Compared_clusters = "all", Method = "Cepo"), c("Simulation", "Labels", "Compared_clusters", "Method"))
  }
}

## One table ####

tables <- c(list(models, real, one), cepo)
columns <- names(models)
out <- do.call(rbind, lapply(tables, function(x) { x[setdiff(columns, names(x))] <- NA; x[columns] }))
order_of <- list(Simulation = c("Count model", "Splatter", "Real cell types, set N", "Real cell types, set S5", "One population"),
                 Counts = c("all", "half", "quarter"), Cells = c("300", "50 to 750", "50", "100", "200", "400", "750"),
                 Labels = c("Simulated", "Seurat, resolution 1", "Seurat, resolution 2"),
                 Compared = c("all", "share a cell type", "do not share a cell type"), Method = c(names(rules), "COSG", "Cepo"))
out <- out[order(match(out$Simulation, order_of$Simulation), match(out$Counts, order_of$Counts), match(out$Cells_in_cluster, order_of$Cells), out$UEGs_per_cluster, out$DEGs_per_cluster,
                 match(out$Labels, order_of$Labels), match(out$Compared_clusters, order_of$Compared), match(out$Method, order_of$Method)), ]
out[sapply(out, is.numeric)] <- lapply(out[sapply(out, is.numeric)], function(i) ifelse(is.nan(i), NA, i))
WriteTable(out, "fdr_and_power.csv")

## Supplementary Table 5 ####

main <- out[out$Simulation %in% c("Count model", "Splatter") & out$Cells_in_cluster %in% "300" & out$Counts %in% "all" & out$DEGs_per_cluster %in% 500 & out$Method != "Wilcoxon, BH" &
              (out$UEGs_per_cluster %in% 20 | (out$UEGs_per_cluster %in% 5 & out$Simulation == "Count model")), ]
main <- main[order(main$Simulation, -main$UEGs_per_cluster), ]
table5 <- data.frame(Setting = sprintf("%s, %d UEGs among 500 DEGs per cluster", main$Simulation, main$UEGs_per_cluster), Method = main$Method,
                     main[, c("Selected", "True_UEGs", "Power_pct", "False_genes", "FDR_pct")])
WriteTable(table5, "supplementary_table5.csv")
print(table5, digits = 3, row.names = FALSE)

## Fewer counts, Splatter with 500 DEGs per cluster ####

depth <- out[out$Simulation == "Splatter" & out$Method == "U > 0.2" & out$Cells_in_cluster %in% "300" & out$DEGs_per_cluster %in% 500 & out$UEGs_per_cluster %in% c(0, 20), ]
with_UEGs <- depth[depth$UEGs_per_cluster == 20, ]
without <- depth[depth$UEGs_per_cluster == 0, ]
new_markers <- do.call(rbind, new_markers)
new_markers <- aggregate(cbind(Markers, New) ~ Counts, new_markers[new_markers$UEGs_per_cluster == 20, ], sum)
depth <- data.frame(Counts = with_UEGs$Counts, with_UEGs[, c("Selected", "True_UEGs", "Power_pct", "False_genes", "FDR_pct")],
                    New_markers_pct = (100 * new_markers$New / new_markers$Markers)[match(with_UEGs$Counts, new_markers$Counts)],
                    Selected_without_UEGs = without$Selected[match(with_UEGs$Counts, without$Counts)])
WriteTable(depth, "count_depth.csv")
print(depth, digits = 3, row.names = FALSE)

## Lists of 20 genes ####

top_20 <- MeanOverClusters(do.call(rbind, top_20), c("Simulation", "Method"))
top_20 <- top_20[, c("Simulation", "Method", "Selected", "True_UEGs", "False_genes", "FDR_pct")]
WriteTable(top_20, "lists_of_20_genes.csv")
print(top_20, digits = 3, row.names = FALSE)

## AUROC ####

auroc <- aggregate(AUROC ~ Method + Counts + Cells_in_cluster + DEGs_per_cluster + UEGs_per_cluster + Simulation, AddAllSizes(auroc), mean)
auroc <- auroc[order(auroc$Simulation, match(auroc$Counts, order_of$Counts), match(auroc$Cells_in_cluster, order_of$Cells), auroc$UEGs_per_cluster, auroc$DEGs_per_cluster,
                     match(auroc$Method, c("U-score", "PairMax p-value", "Wilcoxon p-value", "Wilcoxon log2 fold change", "COSG", "Cepo"))),
               c("Simulation", "UEGs_per_cluster", "DEGs_per_cluster", "Cells_in_cluster", "Counts", "Method", "AUROC")]
WriteTable(auroc, "auroc.csv")
