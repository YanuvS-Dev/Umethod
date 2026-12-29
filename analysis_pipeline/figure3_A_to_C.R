# Figure 3, panels A to C ####
# The markers of the colon dataset (gene_lists/colon.csv, top 5 genes with U > 0.2) on five Visium
# HD sections of 10x Genomics, spots of 2 micrometers. A and B: mean count of the markers of every
# cluster. C: the signature with the highest mean count in every spot, for four signatures.

source(here::here("analysis_pipeline", "paths.R"))
suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(cowplot))
suppressPackageStartupMessages(library(scales))
suppressPackageStartupMessages(library(Umethod))

colon_gene_set <- as.matrix(read.csv(here::here("analysis_pipeline", "gene_lists", "colon.csv"), check.names = FALSE, colClasses = "character"))

# The signature map of a section, from its spots of 2 micrometers. It is made once and saved.
maps_dir <- file.path(data_dir, "signature_maps")
SectionMap <- function(section) {
  map_file <- file.path(maps_dir, sprintf("datainput_control%s.rds", section))
  if (!file.exists(map_file)) {
    folder <- file.path(visium_dir, section, "2um")
    seurat_object <- CreateImageData(
      counts_matrix = Read10X(file.path(folder, "filtered_feature_bc_matrix")),
      poaraq = arrow::read_parquet(file.path(folder, "spatial", "tissue_positions.parquet")),
      markers = c(colon_gene_set)
    )
    dir.create(maps_dir, showWarnings = FALSE)
    saveRDS(UmethodSignatureMap(seurat_object = seurat_object, gene_set = colon_gene_set), map_file)
  }
  readRDS(map_file)
}

# Figure 3 A and B, one panel for every section ####
make_section_panel <- function(section) {
  dc <- SectionMap(section)

  dc$signature_colors <- hue_pal()(n = 15)[-14][-c(6, 7, 14)]
  dc$signature_colors[11] <- "palevioletred4"

  res <- MakeVisiumPanels(dc)
  g <- res$plots
  gempty <- ggplot() + theme_void()

  row1 <- plot_grid(gempty, g[[11]], g[[1]], g[[2]], g[[3]], g[[4]], nrow = 1)
  row2 <- plot_grid(g[[5]], g[[6]], g[[7]], g[[8]], g[[9]], g[[10]], nrow = 1)
  spacer <- ggdraw()
  panel <- plot_grid(row1, spacer, row2, ncol = 1, rel_heights = c(1, 0.1, 1))

  ggsave(
    file.path(figures_dir, sprintf("Figure3_%s.png", section)),
    plot = panel, width = 6 * 5 * 0.66, height = (2 * 5 * 1.1) * 0.66,
    units = "in", dpi = 400, limitsize = FALSE, bg = "white", device = ragg::agg_png
  )

  # The bar is drawn as 350 micrometers if the spots cover the full 6500 micrometers of the slide.
  # Its exact length follows from the size of one pixel.
  bar_px <- 350 / (6500 / diff(range(dc$signatureLong$pxl_col_in_fullres, na.rm = TRUE)))
  cat(sprintf("Scale bar in Figure 3 A and B, %s: %.0f micrometers\n", section, bar_px * um_per_px[[section]]))

  dc$highest_score_data
}

sections <- c("NAT5", "NAT3", "CRC1", "CRC2", "CRC5")
# Micrometers per pixel of the image, from the positions of the spots
um_per_px <- c(NAT5 = 0.273792, NAT3 = 0.273838, CRC1 = 0.273801, CRC2 = 0.273978, CRC5 = 0.273791)
highest_score_by_section <- list()
for (s in sections) {
  highest_score_by_section[[s]] <- make_section_panel(s)
  gc()
}

# Figure 3 C, the strongest signature in every spot, four signatures in NAT3 and NAT5 ####
selected_classes <- c(
  "Signature.Adamdec1 Fibro",
  "Signature.General Fibro",
  "Signature.Plasma",
  "Signature.Epithelial"
)
legend_labels <- c(
  "Signature.Adamdec1 Fibro" = "Adamdec1 Fibro",
  "Signature.General Fibro"  = "General Fibro",
  "Signature.Plasma"         = "Plasma",
  "Signature.Epithelial"     = "Epithelial"
)

all_levels <- unique(c(
  levels(highest_score_by_section$NAT3$Class),
  levels(highest_score_by_section$NAT5$Class)
))
full_palette <- setNames(hue_pal()(length(all_levels)), all_levels)
selected_colors <- full_palette[selected_classes]
selected_colors[["Signature.Epithelial"]]     <- "palevioletred4"
selected_colors[["Signature.Adamdec1 Fibro"]] <- "#E58700"
selected_colors[["Signature.General Fibro"]]  <- "#C99800"
selected_colors[["Signature.Plasma"]]         <- "#B983FF"

square_limits <- function(df) {
  xlim <- range(df$pxl_col_in_fullres, na.rm = TRUE)
  ylim <- range(df$pxl_row_in_fullres, na.rm = TRUE)
  dx <- diff(xlim); dy <- diff(ylim)
  if (dx > dy) {
    mid <- mean(ylim); ylim <- c(mid - dx / 2, mid + dx / 2)
  } else {
    mid <- mean(xlim); xlim <- c(mid - dy / 2, mid + dy / 2)
  }
  list(xlim = xlim, ylim = ylim)
}

MakeClassMapPlot_single <- function(highest_score_data, selected_classes, selected_colors, legend_labels, section,
                                     capture_um = 6500, scalebar_um = 350, point_size = 0.1, scalebar_lwd = 1.5) {
  df <- highest_score_data
  df <- df[df$Class %in% selected_classes, , drop = FALSE]
  df$Class <- factor(df$Class, levels = selected_classes)

  lim <- square_limits(df)
  xlim <- lim$xlim; ylim <- lim$ylim
  um_per_px_section <- um_per_px[[section]]
  bar_px <- scalebar_um / (capture_um / diff(xlim))
  inset_x <- 0.02 * diff(xlim)
  inset_y <- 0.02 * diff(ylim)
  y_bar <- ylim[2] - inset_y

  cat(sprintf("Scale bar in Figure 3 C, %s: %.0f micrometers\n", section, bar_px * um_per_px_section))

  ggplot(df, aes(x = pxl_col_in_fullres, y = pxl_row_in_fullres, color = Class)) +
    geom_point(size = point_size) +
    annotate("segment", x = xlim[2] - inset_x - bar_px, xend = xlim[2] - inset_x,
             y = y_bar, yend = y_bar, linewidth = scalebar_lwd, color = "black") +
    theme_void() +
    scale_color_manual(values = selected_colors, drop = FALSE) +
    scale_y_reverse(limits = c(ylim[2], ylim[1]), expand = c(0, 0)) +
    scale_x_continuous(limits = xlim, expand = c(0, 0)) +
    coord_fixed() +
    theme(plot.background = element_rect(fill = "white", color = NA),
          panel.background = element_rect(fill = "white", color = NA),
          plot.margin = margin(0, 0, 0, 0), legend.position = "none")
}

NAT3_markers <- MakeClassMapPlot_single(highest_score_by_section$NAT3, selected_classes, selected_colors, legend_labels, "NAT3")
NAT5_markers <- MakeClassMapPlot_single(highest_score_by_section$NAT5, selected_classes, selected_colors, legend_labels, "NAT5")

mucosa2plot <- cowplot::plot_grid(NAT3_markers, NULL, NAT5_markers, ncol = 1, rel_heights = c(1, 0.05, 1))
ggsave(file.path(figures_dir, "Figure3C_NAT3and5.png"), plot = mucosa2plot, width = 4, height = 4 * (2 + 0.05), units = "in", bg = "white")

legend_df <- data.frame(x = 1:4, y = 1:4, Class = factor(selected_classes, levels = selected_classes))
legend_final <- ggplot(legend_df, aes(x, y, color = Class)) +
  geom_point(size = 5) +
  scale_color_manual(values = selected_colors, labels = legend_labels, drop = FALSE) +
  guides(color = guide_legend(title = "Cell type", ncol = 2, byrow = TRUE, override.aes = list(size = 6))) +
  theme_void() +
  theme(legend.position = "bottom", legend.title.position = "top",
        legend.title = element_text(size = 16, face = "bold", hjust = 0.5),
        legend.text = element_text(size = 14),
        legend.key.width = unit(1.5, "lines"), legend.key.height = unit(1.5, "lines"))
ggsave(file.path(figures_dir, "Figure3C_legend.png"), plot = legend_final, width = 10, height = 5, units = "in", bg = "white")
