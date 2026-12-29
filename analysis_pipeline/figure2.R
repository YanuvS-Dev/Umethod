# Figure 2 ####
# Two breast cancer datasets (Cords et al., Wu et al.) and two pancreatic cancer datasets (Werba et
# al., Peng et al.): UMAP and top 5 markers (U > 0.2) of each, and the overlap of the top 10 genes
# between the two datasets of a cancer, for the U-method and for the Wilcoxon test.

source(here::here("analysis_pipeline", "paths.R"))
suppressPackageStartupMessages({
  library(Umethod)
  library(Seurat)
  library(ggplot2)
  library(cowplot)
  library(scales)
  library(dplyr)
  library(tibble)
})

# The cell types in the order of the figure. The macrophages and monocytes are called myeloid cells
OrderCelltypes <- function(obj, celltype_order) {
  celltype <- as.character(obj$Celltype)
  celltype[celltype == "Monocyte/Macrophage"] <- "Myeloid cells"
  stopifnot(all(celltype %in% celltype_order))
  obj$Celltype <- factor(celltype, levels = celltype_order)
  obj
}

# Load the breast datasets ####

breast_order <- c(
  "iCAF", "myCAF", "apCAF", "CAP", "CAF else", "Endothelial",
  "Myeloid cells", "T-cells", "B-cells", "Plasma",
  "Epithelial/Cancer", "Dividing", "mast cells"
)
seurat_harmonized_cords <- OrderCelltypes(readRDS(file.path(data_dir, "Cordsscobject.rds")), breast_order)
seurat_harmonized_wu <- OrderCelltypes(readRDS(file.path(data_dir, "Wuscobject.rds")), breast_order[-length(breast_order)])

# Breast U-method markers and top panel ####
## U-method marker extraction (n=5 for dotplot panels) ####
UmethodResults_cords <- FindUniqueMarkers(
  obj = seurat_harmonized_cords,
  group_by = "Celltype",
  Uscore = 0.2,
  omitCluster = c("apCAF", "CAF else", "Dividing"),
  n = 5
)

UmethodResults_wu <- FindUniqueMarkers(
  obj = seurat_harmonized_wu,
  group_by = "Celltype",
  Uscore = 0.2,
  omitCluster = c("apCAF", "CAF else", "Dividing"),
  n = 5
)

## Breast UMAP + dotplot (Cords) ####
highlighted_celltypes <- c("apCAF", "CAF else", "Dividing")
celltype_levels <- levels(seurat_harmonized_cords$Celltype)

umap_plot <- DimPlot(
  object = seurat_harmonized_cords,
  reduction = "UMAP_on_harmony",
  pt.size = 0.5,
  group.by = "Celltype",
  raster = FALSE
) +
  scale_color_manual(values = hue_pal()(n = 13)) +
  theme_void() +
  labs(title = "") +
  theme(
    legend.text = element_text(size = 20),   # labels
    legend.title = element_text(size = 22),  # "Celltype"
    legend.key.size = unit(6, "mm")          # box size
  )

umap_width <- 0.75
umap_plot_wrapped <- ggdraw() +
  draw_plot(umap_plot, x = (1 - umap_width)/2, y = 0, 
            width = umap_width, height = 1)

dot_max <- 8

dotplot <- DotPlot(
  seurat_harmonized_cords,
  features = c(UmethodResults_cords$gene_set),
  group.by = "Celltype",
  scale = FALSE,dot.scale = dot_max 
) +
  labs(x = "Top UEGs", y = "") +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 20),
    axis.text.y = element_text(
      size = 20,
      color = ifelse(celltype_levels %in% highlighted_celltypes, "red", "black"),
      face = ifelse(celltype_levels %in% highlighted_celltypes, "bold", "plain")
    ),
    panel.background = element_rect(fill = "white"),
    plot.background = element_rect(fill = "white"),
    legend.title = element_blank(),
    plot.margin = margin(t = 5, r = 100, b = 20, l = 5, unit = "pt"),
    text = element_text(size = 20)
  ) +
  scale_size(range = c(0, dot_max), limits = c(0, 100), breaks = c(0,25,50,75,100))

left_panel_inner <- plot_grid(
  umap_plot_wrapped,
  NULL,
  dotplot,
  ncol = 1,
  rel_heights = c(1, 0.15, 1),
  labels = c("", "", ""),
  label_size = 35,
  label_y = 0.9
)

left_panel_breast <- ggdraw() +
  draw_plot(left_panel_inner, x = 0, y = 0, width = 0.95, height = 1)

## Breast UMAP + dotplot (Wu) ####
celltype_levels <- levels(seurat_harmonized_wu$Celltype)

umap_plot <- DimPlot(
  object = seurat_harmonized_wu,
  reduction = "UMAP_on_harmony",
  pt.size = 0.5,
  group.by = "Celltype",
  raster = FALSE
) +
  scale_color_manual(values = hue_pal()(n = 13)) +
  theme_void() +
  labs(title = "") +
  theme(
    legend.text = element_text(size = 20),   # labels
    legend.title = element_text(size = 22),  # "Celltype"
    legend.key.size = unit(6, "mm")          # box size
  )

umap_width <- 0.75
umap_plot_wrapped <- ggdraw() +
  draw_plot(umap_plot, x = (1 - umap_width)/2, y = 0, 
            width = umap_width, height = 1)

dotplot <- DotPlot(
  seurat_harmonized_wu,
  features = c(UmethodResults_wu$gene_set),
  group.by = "Celltype",
  scale = FALSE,dot.scale = dot_max 
) +
  labs(x = "Top UEGs", y = "") +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 20),
    axis.text.y = element_text(
      size = 20,
      color = ifelse(celltype_levels %in% highlighted_celltypes, "red", "black"),
      face = ifelse(celltype_levels %in% highlighted_celltypes, "bold", "plain")
    ),
    panel.background = element_rect(fill = "white"),
    plot.background = element_rect(fill = "white"),
    legend.title = element_blank(),
    plot.margin = margin(t = 5, r = 5, b = 20, l = 5, unit = "pt"),
    text = element_text(size = 20)
  ) +
  scale_size(range = c(0, dot_max), limits = c(0, 100), breaks = c(0,25,50,75,100))

right_panel_inner <- plot_grid(
  umap_plot_wrapped,
  NULL,
  dotplot,
  ncol = 1,
  rel_heights = c(1, 0.15, 1),
  labels = c("", "", ""),
  label_size = 35,
  label_y = 0.9
)

right_panel_breast <- ggdraw() +
  draw_plot(right_panel_inner, x = 0, y = 0, width = 0.95, height = 1)

breast_top <- plot_grid(left_panel_breast, right_panel_breast, nrow = 1)

# Load the PDAC datasets ####

celltype_order <- c(
  "iCAF", "myCAF", "apCAF", "CAF else", "CAP", "Endothelial",
  "Myeloid cells", "T-cells", "B-cells", "Plasma",
  "Epithelial", "Ductal cells", "Islets", "Dividing", "Mast cells"
)
seurat_harmonized_Pan <- OrderCelltypes(readRDS(file.path(data_dir, "Werbascobject.rds")), celltype_order)
seurat_peng <- OrderCelltypes(readRDS(file.path(data_dir, "Pengscobject.rds")), celltype_order[-length(celltype_order)])

# PDAC U-method markers and top panel ####
## U-method marker extraction (n=5 for dotplot panels) ####
UmethodResults_werba <- FindUniqueMarkers(
  obj = seurat_harmonized_Pan,
  group_by = "Celltype",
  Uscore = 0.2,
  omitCluster = c("apCAF", "CAF else", "Dividing"),
  n = 5
)

UmethodResults_peng <- FindUniqueMarkers(
  obj = seurat_peng,
  group_by = "Celltype",
  Uscore = 0.2,
  omitCluster = c("apCAF", "CAF else", "Dividing"),
  n = 5
)

## PDAC UMAP + dotplot (Werba) ####
highlighted_celltypes <- c("apCAF", "CAF else", "Dividing")
celltype_levels <- levels(seurat_harmonized_Pan$Celltype)

umap_plot <- DimPlot(
  object = seurat_harmonized_Pan,
  reduction = "UMAP_on_harmony",
  pt.size = 0.5,
  group.by = "Celltype",
  raster = FALSE
) +
  scale_color_manual(values = hue_pal()(n = 15)) +
  theme_void() +
  labs(title = "") +
  theme(
    legend.text = element_text(size = 20),   # labels
    legend.title = element_text(size = 22),  # "Celltype"
    legend.key.size = unit(6, "mm")          # box size
  )

umap_width <- 0.75
umap_plot_wrapped <- ggdraw() +
  draw_plot(umap_plot, x = (1 - umap_width)/2, y = 0, 
            width = umap_width, height = 1)

dotplot <- DotPlot(
  seurat_harmonized_Pan,
  features = c(UmethodResults_werba$gene_set),
  group.by = "Celltype",
  scale = FALSE,dot.scale = dot_max 
) +
  labs(x = "Top UEGs", y = "") +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 20),
    axis.text.y = element_text(
      size = 20,
      color = ifelse(celltype_levels %in% highlighted_celltypes, "red", "black"),
      face = ifelse(celltype_levels %in% highlighted_celltypes, "bold", "plain")
    ),
    panel.background = element_rect(fill = "white"),
    plot.background = element_rect(fill = "white"),
    legend.title = element_blank(),
    plot.margin = margin(t = 5, r = 100, b = 20, l = 5, unit = "pt"),
    text = element_text(size = 20)
  )+
  scale_size(range = c(0, dot_max), limits = c(0, 100), breaks = c(0,25,50,75,100))

left_panel_inner <- plot_grid(
  umap_plot_wrapped,
  NULL,
  dotplot,
  ncol = 1,
  rel_heights = c(1, 0.15, 1),
  labels = c("", "", ""),
  label_size = 35,
  label_y = 0.9
)

left_panel_pdac <- ggdraw() +
  draw_plot(left_panel_inner, x = 0, y = 0, width = 0.95, height = 1)

## PDAC UMAP + dotplot (Peng) ####
celltype_levels <- levels(seurat_peng$Celltype)

umap_plot <- DimPlot(
  object = seurat_peng,
  reduction = "UMAP_on_harmony",
  pt.size = 0.5,
  group.by = "Celltype",
  raster = FALSE
) +
  scale_color_manual(values = hue_pal()(n = 15)) +
  theme_void() +
  labs(title = "") +
  theme(
    legend.text = element_text(size = 20),   # labels
    legend.title = element_text(size = 22),  # "Celltype"
    legend.key.size = unit(6, "mm")          # box size
  )

umap_width <- 0.75
umap_plot_wrapped <- ggdraw() +
  draw_plot(umap_plot, x = (1 - umap_width)/2, y = 0, 
            width = umap_width, height = 1)

dotplot <- DotPlot(
  seurat_peng,
  features = c(UmethodResults_peng$gene_set),
  group.by = "Celltype",
  scale = FALSE,dot.scale = dot_max 
) +
  labs(x = "Top UEGs", y = "") +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 20),
    axis.text.y = element_text(
      size = 20,
      color = ifelse(celltype_levels %in% highlighted_celltypes, "red", "black"),
      face = ifelse(celltype_levels %in% highlighted_celltypes, "bold", "plain")
    ),
    panel.background = element_rect(fill = "white"),
    plot.background = element_rect(fill = "white"),
    legend.title = element_blank(),
    plot.margin = margin(t = 5, r = 5, b = 20, l = 5, unit = "pt"),
    text = element_text(size = 20)
  )+
  scale_size(range = c(0, dot_max), limits = c(0, 100), breaks = c(0,25,50,75,100))

right_panel_inner <- plot_grid(
  umap_plot_wrapped,
  NULL,
  dotplot,
  ncol = 1,
  rel_heights = c(1, 0.15, 1),
  labels = c("", "", ""),
  label_size = 35,
  label_y = 0.9
)

right_panel_pdac <- ggdraw() +
  draw_plot(right_panel_inner, x = 0, y = 0, width = 0.95, height = 1)

pdac_top <- plot_grid(left_panel_pdac, right_panel_pdac, nrow = 1)

# Overlap heatmaps ####
omit_ct <- c("apCAF", "CAF else", "Dividing")

UmethodResults_cords_ol <- FindUniqueMarkers(obj = seurat_harmonized_cords, group_by = "Celltype", omitCluster = omit_ct, n = 10)
UmethodResults_wu_ol    <- FindUniqueMarkers(obj = seurat_harmonized_wu,    group_by = "Celltype", omitCluster = omit_ct, n = 10)
UmethodResults_werba_ol <- FindUniqueMarkers(obj = seurat_harmonized_Pan,   group_by = "Celltype", omitCluster = omit_ct, n = 10)
UmethodResults_peng_ol  <- FindUniqueMarkers(obj = seurat_peng,            group_by = "Celltype", omitCluster = omit_ct, n = 10)

Idents(seurat_harmonized_cords) <- "Celltype"
markers_cords <- FindAllMarkers(seurat_harmonized_cords, assay = "RNA", group.by = "Celltype", only.pos = TRUE, test.use = "wilcox")
Idents(seurat_harmonized_wu) <- "Celltype"
markers_wu <- FindAllMarkers(seurat_harmonized_wu, assay = "RNA", group.by = "Celltype", only.pos = TRUE, test.use = "wilcox")
Idents(seurat_harmonized_Pan) <- "Celltype"
markers_werba <- FindAllMarkers(seurat_harmonized_Pan, assay = "RNA", group.by = "Celltype", only.pos = TRUE, test.use = "wilcox")
Idents(seurat_peng) <- "Celltype"
markers_peng <- FindAllMarkers(seurat_peng, assay = "RNA", group.by = "Celltype", only.pos = TRUE, test.use = "wilcox")

wilcox_cords <- markers_cords %>%
  dplyr::filter(abs(avg_log2FC) > 2, p_val_adj < 0.05) %>%
  dplyr::mutate(cluster = as.character(cluster)) %>%
  dplyr::group_by(cluster) %>%
  dplyr::slice_max(order_by = abs(avg_log2FC), n = 10, with_ties = FALSE) %>%
  dplyr::summarise(genes = list(gene), .groups = "drop") %>%
  tibble::deframe()

wilcox_wu <- markers_wu %>%
  dplyr::filter(abs(avg_log2FC) > 2, p_val_adj < 0.05) %>%
  dplyr::mutate(cluster = as.character(cluster)) %>%
  dplyr::group_by(cluster) %>%
  dplyr::slice_max(order_by = abs(avg_log2FC), n = 10, with_ties = FALSE) %>%
  dplyr::summarise(genes = list(gene), .groups = "drop") %>%
  tibble::deframe()

wilcox_werba <- markers_werba %>%
  dplyr::filter(abs(avg_log2FC) > 2, p_val_adj < 0.05) %>%
  dplyr::mutate(cluster = as.character(cluster)) %>%
  dplyr::group_by(cluster) %>%
  dplyr::slice_max(order_by = abs(avg_log2FC), n = 10, with_ties = FALSE) %>%
  dplyr::summarise(genes = list(gene), .groups = "drop") %>%
  tibble::deframe()

wilcox_peng <- markers_peng %>%
  dplyr::filter(abs(avg_log2FC) > 2, p_val_adj < 0.05) %>%
  dplyr::mutate(cluster = as.character(cluster)) %>%
  dplyr::group_by(cluster) %>%
  dplyr::slice_max(order_by = abs(avg_log2FC), n = 10, with_ties = FALSE) %>%
  dplyr::summarise(genes = list(gene), .groups = "drop") %>%
  tibble::deframe()

# Share of the ten genes that both datasets have. An empty tile is 0
make_overlap_heatmap <- function(markers_A, markers_B, class_order, axis_size = 25) {
  results <- expand.grid(row = class_order, col = class_order, stringsAsFactors = FALSE)
  results$overlap <- mapply(function(row_class, col_class) {
    length(intersect(na.omit(markers_A[[row_class]]), na.omit(markers_B[[col_class]]))) / 10
  }, results$row, results$col)
  results$row <- factor(results$row, levels = class_order)
  results$col <- factor(results$col, levels = class_order)
  print(results[results$overlap > 0, ], row.names = FALSE)

  ggplot(results, aes(x = col, y = row, fill = overlap)) +
    geom_tile(color = "grey80") +
    geom_text(data = results[results$overlap > 0, ], aes(label = sprintf("%.1f", overlap)), size = 9, color = "white") +
    scale_fill_gradient(low = "#cce5ff", high = "black", limits = c(0, 1), name = "Overlap\n(shared / 10)") +
    theme_minimal(base_size = 20) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = axis_size),
      axis.text.y = element_text(size = axis_size),
      axis.title = element_blank(),
      panel.grid = element_blank(),
      plot.margin = margin(t = 0, r = 0, b = 0, l = 25, unit = "pt")
    ) +
    coord_fixed()
}

# Without the mast cells, which only one of the two datasets has
breast_class_order <- setdiff(levels(seurat_harmonized_wu$Celltype), omit_ct)
pdac_class_order <- setdiff(levels(seurat_peng$Celltype), omit_ct)

hm_breast_um <- make_overlap_heatmap(as.data.frame(UmethodResults_cords_ol$gene_set), as.data.frame(UmethodResults_wu_ol$gene_set), breast_class_order)
hm_breast_wx <- make_overlap_heatmap(wilcox_cords, wilcox_wu, breast_class_order)

hm_pdac_um <- make_overlap_heatmap(as.data.frame(UmethodResults_werba_ol$gene_set), as.data.frame(UmethodResults_peng_ol$gene_set), pdac_class_order)
hm_pdac_wx <- make_overlap_heatmap(wilcox_werba, wilcox_peng, pdac_class_order)

heatmap_row <- plot_grid(
  plot_grid(hm_breast_um, hm_breast_wx, nrow = 1),
  NULL,
  plot_grid(hm_pdac_um, hm_pdac_wx, nrow = 1),
  nrow = 1,
  rel_widths = c(1, 0.2, 1)
)

# Final assembly ####
top_row <- plot_grid(
  breast_top,
  NULL,
  pdac_top,
  nrow = 3,
  rel_heights = c(1, 0.12, 1)
)

final_figure <- plot_grid(
  top_row,
  NULL,
  heatmap_row,
  ncol = 1,
  rel_heights = c(2.2, 0.15, 1.05)
)

# Save ####
ggsave(
  file.path(figures_dir, "Figure2.png"),
  plot = final_figure,
  width = 48,
  height = 50,
  units = "in",
  bg = "white",
  dpi = 300,limitsize = F
)

ggsave(
  file.path(figures_dir, "Figure2.pdf"),
  plot = final_figure,
  width = 50,
  height = 55/1.2,
  units = "in",
  bg = "white",
  dpi = 300,limitsize = F
)

