# Supplementary Figure 4 ####
# Colon dataset (Lee et al.): the epithelial cells are divided by their sample, "Epithelial" from
# normal tissue and "Cancer" from tumors, and the U-method finds the markers of each. Panel C shows
# both signatures on a Visium HD section of a tumor.

source(here::here("analysis_pipeline", "paths.R"))
suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(cowplot))
suppressPackageStartupMessages(library(scales))
suppressPackageStartupMessages(library(Umethod))

seurat_Full <- readRDS(file.path(data_dir, "ColonSinglecellDataLeeForUmethodPaperFull.rds"))

levels(seurat_Full$CelltypeFull)[2] <- levels(seurat_Full$Celltype)[5] <- "Pericyte"
levels(seurat_Full$CelltypeFull)[4] <- levels(seurat_Full$Celltype)[8] <- "Monocyte/Granulocyte"
levels(seurat_Full$CelltypeFull)[5] <- levels(seurat_Full$Celltype)[9] <- "T-cell"
levels(seurat_Full$CelltypeFull)[6] <- levels(seurat_Full$Celltype)[10] <- "B cell"

remember_levels <- levels(seurat_Full$Celltype)
seurat_Full$Celltype <- as.character(seurat_Full$Celltype)
seurat_Full$Celltype[seurat_Full$Celltype == "Epithelial" & seurat_Full$NormalTumor == "Tumor"] <- "Cancer"
seurat_Full$Celltype <- as.factor(seurat_Full$Celltype)
seurat_Full$Celltype <- ordered(seurat_Full$Celltype, c(remember_levels[-13], "Cancer", remember_levels[13]))

UmethodResults <- FindUniqueMarkers(
  obj = seurat_Full,
  group_by = "Celltype",
  Uscore = 0.2,
  omitCluster = c("Stroma Else", "Small immune/Neuron"), n = 5
)

# Panel A, normal and tumor samples ####
umap_plot <- DimPlot(
  object = seurat_Full,
  reduction = "UMAP_on_harmony",
  pt.size = 0.5,
  group.by = "Celltype",
  split.by = "NormalTumor",
  ncol = 2
) +
  scale_color_manual(values = scales::hue_pal()(14)) +
  theme_void() +
  labs(title = "") +
  theme(
    text = element_text(size = 20),
    plot.margin = margin(t = 5, r = 5, b = 40, l = 5)
  )

# Panel B, top 5 markers ####
highlighted_celltypes <- c("Stroma Else", "Small immune/Neuron")
celltype_levels <- levels(seurat_Full$Celltype)

dotplot <- DotPlot(seurat_Full,
                    features = c(UmethodResults$gene_set),
                    group.by = "Celltype",
                    scale = FALSE) +
  labs(x = "Top UEGs", y = "") +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 15),
    axis.text.y = element_text(size = 15,
                                color = ifelse(celltype_levels %in% highlighted_celltypes, "red", "black"),
                                face  = ifelse(celltype_levels %in% highlighted_celltypes, "bold", "plain")),
    panel.background = element_rect(fill = "white"),
    plot.background = element_rect(fill = "white"),
    legend.title = element_blank(),
    plot.margin = margin(t = 5, r = 5, b = 20, l = 15, unit = "pt")
  ) +
  theme(text = element_text(size = 15))

final_plot_AB <- plot_grid(umap_plot, dotplot, ncol = 1, rel_heights = c(1, 1.4))
ggsave(file.path(figures_dir, "SupFigure4_AB.png"), plot = final_plot_AB, width = 20, height = 20, units = "in", dpi = 300, bg = "white")

write.csv(UmethodResults$gene_set, here::here("analysis_pipeline", "gene_lists", "colon_with_cancer.csv"), row.names = FALSE)

# Panel C, the Epithelial and Cancer signatures on the section CRC2, spots of 2 micrometers ####

counts_matrix <- Read10X(file.path(visium_dir, "CRC2", "2um", "filtered_feature_bc_matrix"))
poaraq <- arrow::read_parquet(file.path(visium_dir, "CRC2", "2um", "spatial", "tissue_positions.parquet"))
seurat_object <- CreateImageData(counts_matrix = counts_matrix, poaraq = poaraq, markers = c(UmethodResults$gene_set))
datainput_control <- UmethodSignatureMap(seurat_object = seurat_object, gene_set = UmethodResults$gene_set)

panels <- MakeVisiumPanels(datainput_control)
show <- which(datainput_control$Classlist %in% c("Signature.Epithelial", "Signature.Cancer"))
panel_c <- plot_grid(plotlist = panels$plots[show], nrow = 1)
ggsave(file.path(figures_dir, "SupFigure4_C.png"), plot = panel_c, width = 10, height = 5, units = "in", dpi = 300, bg = "white")
