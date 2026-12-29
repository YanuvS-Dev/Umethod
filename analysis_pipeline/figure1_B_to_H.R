# Figure 1, panels B to H ####
# Colon dataset (Lee et al.): UMAP, top 5 markers of every cluster (U > 0.2) and marker maps, for
# all cells and for the stroma. The mixed groups "Stroma Else" and "Small immune/Neuron" are left
# out of the comparison (in red). Both axes of every UMAP have the same scale.
# Writes Figure1_B_to_H, and every panel alone (Figure1_B to Figure1_H), as png and pdf.

source(here::here("analysis_pipeline", "paths.R"))
suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(cowplot))
suppressPackageStartupMessages(library(patchwork))
suppressPackageStartupMessages(library(scales))
suppressPackageStartupMessages(library(Umethod))

seurat_Full <- readRDS(file.path(data_dir, "ColonSinglecellDataLeeForUmethodPaperFull.rds"))
seurat_harmonized <- readRDS(file.path(data_dir, "ColonSinglecellDataLeeForUmethodPaperStroma.rds"))
levels(seurat_Full$CelltypeFull)[2] <- levels(seurat_Full$Celltype)[5] <- levels(seurat_harmonized$Celltype)[4] <- "Pericyte"
levels(seurat_Full$CelltypeFull)[4] <- levels(seurat_Full$Celltype)[8] <- "Monocyte/Granulocyte"
levels(seurat_Full$CelltypeFull)[5] <- levels(seurat_Full$Celltype)[9] <- "T-cell"
levels(seurat_Full$CelltypeFull)[6] <- levels(seurat_Full$Celltype)[10] <- "B cell"

levels(seurat_harmonized$Celltype)[6] <- "CAF-like T-cell"
seurat_harmonized$Celltype <- ordered(seurat_harmonized$Celltype, levels(seurat_harmonized$Celltype)[c(1, 2, 3, 5, 4, 6, 7)])
seurat_harmonized$NormalTumor <- ifelse(seurat_harmonized$NormalTumor == "N", "Normal", "Tumor")

# UEGs ####

## All cells, before and after the subclustering of the stroma ####
UmethodResultsFull <- FindUniqueMarkers(
  obj = seurat_Full,
  group_by = "CelltypeFull",
  Uscore = 0.2,
  omitCluster = "Small immune/Neuron", n = 5
)

UmethodResults <- FindUniqueMarkers(
  obj = seurat_Full,
  group_by = "Celltype",
  Uscore = 0.2,
  omitCluster = c("Stroma Else", "Small immune/Neuron"), n = 5
)

## The stroma alone ####
UmethodResultsStroma <- FindUniqueMarkers(
  obj = seurat_harmonized,
  group_by = "Celltype",
  Uscore = 0.2, n = 5
)

# The marker lists of the tissue maps, Figure 3 A to C and Supplementary Figure 5
write.csv(UmethodResults$gene_set, here::here("analysis_pipeline", "gene_lists", "colon.csv"), row.names = FALSE)

# UMAPs (B, D, F) ####
# coord_fixed() gives both axes the same scale

umap_theme <- theme_void() +
  theme(
    text = element_text(size = 22),
    legend.text = element_text(size = 18),
    plot.background = element_rect(fill = "white", color = NA),
    plot.margin = margin(t = 10, r = 10, b = 10, l = 10)
  )

panel_B <- DimPlot(seurat_Full, reduction = "UMAP_on_harmony", pt.size = 0.5, group.by = "CelltypeFull") +
  scale_color_manual(values = hue_pal()(n = 9)) +
  coord_fixed() +
  labs(title = NULL) +
  umap_theme

panel_D <- DimPlot(seurat_harmonized, reduction = "UMAP_on_harmony", pt.size = 0.5, group.by = "Celltype", split.by = "NormalTumor") +
  scale_color_manual(values = colorspace::rainbow_hcl(7)) +
  coord_fixed() +
  labs(title = NULL) +
  umap_theme +
  theme(panel.spacing = unit(1, "cm"))

FinalclusteringColors <- hue_pal()(n = 15)[-14]
FinalclusteringColors[12] <- "palevioletred4"

panel_F <- DimPlot(seurat_Full, reduction = "UMAP_on_harmony", pt.size = 0.5, group.by = "Celltype") +
  scale_color_manual(values = FinalclusteringColors) +
  coord_fixed() +
  labs(title = NULL) +
  umap_theme

# Dot plots of the top UEGs (C, E, G) ####

UEGsDotPlot <- function(obj, gene_set, group_by, omitted = NULL) {
  celltype_levels <- levels(obj@meta.data[[group_by]])
  DotPlot(obj, features = na.omit(c(gene_set)), group.by = group_by, scale = FALSE) +
    labs(x = "Top UEGs", y = NULL) +
    guides(color = guide_colorbar(order = 1), size = guide_legend(order = 2)) +
    theme(
      axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 16),
      axis.text.y = element_text(size = 18,
                                 color = ifelse(celltype_levels %in% omitted, "red", "black"),
                                 face  = ifelse(celltype_levels %in% omitted, "bold", "plain")),
      axis.title.x = element_text(size = 20),
      legend.text = element_text(size = 16),
      legend.title = element_blank(),
      panel.background = element_rect(fill = "white"),
      plot.background = element_rect(fill = "white", color = NA),
      plot.margin = margin(t = 10, r = 10, b = 10, l = 40)
    )
}

panel_C <- UEGsDotPlot(seurat_Full, UmethodResultsFull$gene_set, "CelltypeFull", "Small immune/Neuron")
panel_E <- UEGsDotPlot(seurat_harmonized, UmethodResultsStroma$gene_set, "Celltype")
panel_G <- UEGsDotPlot(seurat_Full, UmethodResults$gene_set, "Celltype", c("Stroma Else", "Small immune/Neuron"))

# The first UEG of every cluster (H) ####

panel_H <- FeaturePlot(
  object = seurat_Full,
  features = na.omit(UmethodResults$gene_set[1, ]),
  cols = c("gray", "blue"),
  reduction = "UMAP_on_harmony",
  ncol = 6,
  order = TRUE
) &
  coord_fixed() &
  theme_void() &
  theme(
    plot.title = element_text(size = 20),
    legend.text = element_text(size = 13),
    legend.key.width = unit(0.35, "cm"),
    plot.background = element_rect(fill = "white", color = NA),
    plot.margin = margin(t = 5, r = 5, b = 5, l = 5)
  )

# Every panel alone ####

SavePanel <- function(name, plot, width, height) {
  for (type in c("png", "pdf")) {
    ggsave(file.path(figures_dir, paste0(name, ".", type)), plot = plot, width = width, height = height,
           units = "in", dpi = 300, bg = "white", limitsize = FALSE)
  }
}

SavePanel("Figure1_B", panel_B, 10, 6)
SavePanel("Figure1_C", panel_C, 17, 5.5)
SavePanel("Figure1_D", panel_D, 13, 5.5)
SavePanel("Figure1_E", panel_E, 14, 5.2)
SavePanel("Figure1_F", panel_F, 10, 6)
SavePanel("Figure1_G", panel_G, 17, 5.5)
SavePanel("Figure1_H", panel_H, 27, 7)

# All panels together ####

AddName <- function(name, plot) {
  title <- ggdraw() + draw_label(name, x = 0.01, hjust = 0, size = 34, fontface = "bold")
  plot_grid(title, plot, ncol = 1, rel_heights = c(0.07, 1))
}

Figure1_B_to_H <- plot_grid(
  plot_grid(AddName("B", panel_B), AddName("C", panel_C), rel_widths = c(10, 17)),
  plot_grid(AddName("D", panel_D), AddName("E", panel_E), rel_widths = c(13, 14)),
  plot_grid(AddName("F", panel_F), AddName("G", panel_G), rel_widths = c(10, 17)),
  AddName("H", panel_H),
  ncol = 1,
  rel_heights = c(5.8, 5.6, 5.8, 7.2)
)

SavePanel("Figure1_B_to_H", Figure1_B_to_H, 27, 24.4)
