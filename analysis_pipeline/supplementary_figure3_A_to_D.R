# Supplementary Figure 3, panels A to D ####
# Lung adenocarcinoma dataset: UMAP, top 5 markers of every cluster (U > 0.2), marker maps, and the
# distribution of the U-scores. The mixed groups "Stroma Else" and "Dividing" are left out of the
# comparison. Panel E is made like Figure 3 A and B, with gene_lists/lung.csv and the lung section of
# 10x Genomics.

source(here::here("analysis_pipeline", "paths.R"))
suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(cowplot))
suppressPackageStartupMessages(library(scales))
suppressPackageStartupMessages(library(Umethod))

seurat_harmonized <- readRDS(file.path(data_dir, "Lungadenocarcinoma_HarmonizedAllCellswithStromaandTcells.rds"))
seurat_harmonized$Celltype <- ordered(seurat_harmonized$Celltype,
                                      c("Normal/iCAF","myCAFs","Stroma Else","Smooth Muscle","Endothelial Cells","Monocytes","Helper T-cells","Cytotoxic T cells  NK","B-Cells","Plasma","Ciliated / Epithelial","Alveolar Epithelial","Cycling/Proliferating","Mast Cells"))
levels(seurat_harmonized$Celltype)[5] <- c("Endothelial")
levels(seurat_harmonized$Celltype)[13] <- c("Dividing")
levels(seurat_harmonized$Celltype)[6] <- "Monocytes/Granulocytes"
levels(seurat_harmonized$Celltype)[12] <- "Cancer"
levels(seurat_harmonized$Celltype)[11] <- "Normal Epithelial/Ciliated"
levels(seurat_harmonized$Celltype)[8] <-  "NK/gdT-cell"
levels(seurat_harmonized$Celltype)[7] <- "General T-cells"

UmethodResults <- FindUniqueMarkers(
  obj = seurat_harmonized,
  group_by = "Celltype",
  Uscore = 0.2,
  omitCluster = c("Stroma Else","Dividing"),n = 5
)
write.csv(UmethodResults$gene_set, here::here("analysis_pipeline", "gene_lists", "lung.csv"), row.names = FALSE)

## Plotting

# Top panel
umap_plot <- DimPlot(object = seurat_harmonized, 
                     reduction = "UMAP_on_harmony",
                     pt.size = 0.5, 
                     group.by = "Celltype") + 
  scale_color_manual(values = hue_pal()(n = 15)[-14])+
  theme_void() +
  labs(title = "") +
  theme(text = element_text( size = 20))

highlighted_celltypes <- c("Stroma Else","Dividing")

# Get the celltype levels in DotPlot y-axis order
celltype_levels <- levels(seurat_harmonized$Celltype)

dotplot <- DotPlot(seurat_harmonized, 
                   features = c(UmethodResults$gene_set), 
                   group.by = "Celltype", 
                   scale = FALSE) +
  labs(x = "Top UEGs", y = "") +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5,hjust = 1,size = 15),
    axis.text.y = element_text(size = 15,
                               color = ifelse(celltype_levels %in% highlighted_celltypes, "red", "black"),
                               face  = ifelse(celltype_levels %in% highlighted_celltypes, "bold", "plain")
    ),
    panel.background = element_rect(fill = "white"),
    plot.background = element_rect(fill = "white"),
    legend.title = element_blank(),
    plot.margin = margin(t = 5, r = 5, b = 20, l = 5, unit = "pt")
  )+
  theme(text = element_text(size = 15))

top_panel <- plot_grid(umap_plot, dotplot, ncol = 1, labels = c("", ""),label_size = 35,label_y = 0.9)

# Bottom panel: FeaturePlot with margins and theme_void
feature_plots_raw <- FeaturePlot(
  object = seurat_harmonized,
  features = UmethodResults$gene_set[1,],
  cols = c("gray", "blue"),
  reduction = "UMAP_on_harmony",
  ncol = 3,
  order = TRUE
)

# Apply uniform theme modifications for publication-ready layout
bottom_panel <- feature_plots_raw & 
  theme_void() &
  theme(
    text = element_text( size = 10),
    plot.title = element_text(size = 15),  # 2C title size for marker names
    plot.margin = margin(t = 20, r = 5, b = 0, l = 20)
  )

# Combine top and bottom, ready for portrait
final_plot <- plot_grid(top_panel, bottom_panel, 
                        ncol = 2, 
                        rel_widths = c(1.2, 0.8),  # adjust as needed
                        labels = c("", ""),label_size = 35)

UmethodResultsdist <- FindUniqueMarkers(
  obj = seurat_harmonized,
  group_by = "Celltype",
  Uscore = 0,
  omitCluster =c("Stroma Else","Dividing"),n = 5
)

gboxplot <- ggplot(UmethodResultsdist$gene_list_long, aes(x = Cluster, y = Uscore, fill = Cluster)) +
  geom_boxplot(outlier.size = 0.5, linewidth = 0.8, key_glyph = "path") +
  scale_color_manual(values = hue_pal()(n = 15)[-14])+
  theme_minimal(base_size = 18) +
  theme(
    panel.grid = element_blank(),
    legend.position = "none",  # remove legend since x-axis has cluster info
    axis.title.x = element_text(margin = margin(t = 20)
    ))

FinalplotWithBox <- plot_grid(final_plot,gboxplot,ncol = 1,rel_heights = c(1.5,0.5),labels = c("", ""))

ggsave(file.path(figures_dir, "SupFigure3_A_to_D.png"), plot = FinalplotWithBox, width = 27, height = 15, units = "in", dpi = 300, bg = "white")

ggsave(file.path(figures_dir, "SupFigure3_A_to_D.pdf"), plot = FinalplotWithBox, width = 27/2, height = 15/2, units = "in", dpi = 300, bg = "white")
