# Supplementary Figure 2, panels A to D ####
# Colon dataset (Lee et al.): markers of the Wilcoxon workflow (adjusted p-value below 0.05, log2
# fold change above 2, sorted by the fold change), and their overlap with the U-method markers.
# A and B: all genes. C and D: only genes that more than 25% of the cluster expresses.
# The scripts of the panels E to G are available upon request.

source(here::here("analysis_pipeline", "paths.R"))
suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(cowplot))
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(tibble))
suppressPackageStartupMessages(library(Umethod))

seurat_Full <- readRDS(file.path(data_dir, "ColonSinglecellDataLeeForUmethodPaperFull.rds"))
levels(seurat_Full$CelltypeFull)[2] <- levels(seurat_Full$Celltype)[5] <- "Pericyte"
levels(seurat_Full$CelltypeFull)[4] <- levels(seurat_Full$Celltype)[8] <- "Monocyte/Granulocyte"
levels(seurat_Full$CelltypeFull)[5] <- levels(seurat_Full$Celltype)[9] <- "T-cell"
levels(seurat_Full$CelltypeFull)[6] <- levels(seurat_Full$Celltype)[10] <- "B cell"

Idents(seurat_Full) <- "Celltype"
markers_colon <- FindAllMarkers(
  seurat_Full,
  assay = "RNA",
  group.by = "Celltype",
  only.pos = TRUE,
  test.use = "wilcox"
)

UmethodResults <- FindUniqueMarkers(
  obj = seurat_Full,
  group_by = "Celltype",
  Uscore = 0.2,
  omitCluster = c("Stroma Else", "Small immune/Neuron"),n = 10
)
# Number of U-method markers of every cluster in the comparison, 10 at most
print(colSums(!is.na(UmethodResults$gene_set)))

# Dot plot of the top 5 Wilcoxon markers of every cluster (A, C) ####

WilcoxonDotPlot <- function(min_pct) {
  top_de_genes_colon <- markers_colon %>%
    filter(abs(avg_log2FC) > 2, p_val_adj < 0.05, pct.1 > min_pct) %>%
    group_by(cluster) %>%
    slice_max(order_by = abs(avg_log2FC), n = 5, with_ties = FALSE) %>%
    pull(gene)

  DotPlot(seurat_Full,
          features = unique(top_de_genes_colon),
          group.by = "Celltype",
          scale = FALSE) +
    labs(x = "Top DE markers", y = "") +
    theme(
      axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 15),
      axis.text.y = element_text(size = 15),
      panel.background = element_rect(fill = "white"),
      plot.background = element_rect(fill = "white"),
      legend.title = element_blank(),
      plot.margin = margin(t = 5, r = 100, b = 20, l = 5, unit = "pt"),
      text = element_text(size = 15)
    )
}

# Overlap of the top 10 markers of the two methods (B, D) ####
# Rows are the U-method, columns the Wilcoxon test

OverlapPlot <- function(min_pct) {
  colonWilx <- markers_colon %>%
    filter(abs(avg_log2FC) > 2, p_val_adj < 0.05, pct.1 > min_pct) %>%
    group_by(cluster) %>%
    slice_max(order_by = abs(avg_log2FC), n = 10, with_ties = FALSE) %>%
    summarise(genes = list(gene)) %>%
    deframe()

  class_order <- colnames(UmethodResults$gene_set)
  results <- expand.grid(row = class_order, col = class_order, stringsAsFactors = FALSE)
  results$overlap <- mapply(function(row_class, col_class) {
    row_genes <- na.omit(UmethodResults$gene_set[, row_class])
    col_genes <- colonWilx[[col_class]]
    n_shared <- length(intersect(row_genes, col_genes))
    n_genes <- if (match(col_class, class_order) >= match(row_class, class_order)) length(row_genes) else length(col_genes)
    if (n_genes > 0) n_shared / n_genes else 0
  }, results$row, results$col)
  results$row <- factor(results$row, levels = class_order)
  results$col <- factor(results$col, levels = class_order)
  print(round(results$overlap[results$row == results$col], 2))

  ggplot(results, aes(x = col, y = row)) +
    geom_tile(fill = "#cce5ff", color = "grey80", width = 1, height = 1) +
    geom_tile(aes(alpha = overlap), fill = "black", width = 0.6, height = 0.6) +
    scale_alpha(range = c(0, 1), guide = "none") +
    geom_text(aes(label = sprintf("%.2f", overlap)), size = 7, color = "white") +
    theme_minimal(base_size = 30) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      axis.title = element_blank(),
      legend.position = "none",
      panel.grid = element_blank()
    ) +
    coord_fixed()
}

# Save ####

ggsave(file.path(figures_dir, "SupFigure2_A_C.png"), plot = plot_grid(WilcoxonDotPlot(0), WilcoxonDotPlot(0.25), ncol = 1),
       width = 20, height = 15, units = "in", dpi = 300, bg = "white")
ggsave(file.path(figures_dir, "SupFigure2_B.png"), plot = OverlapPlot(0), width = 15, height = 15, units = "in", dpi = 300, bg = "white")
ggsave(file.path(figures_dir, "SupFigure2_D.png"), plot = OverlapPlot(0.25), width = 15, height = 15, units = "in", dpi = 300, bg = "white")
