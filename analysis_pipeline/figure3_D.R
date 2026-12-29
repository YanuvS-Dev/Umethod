# Figure 3, panel D ####
# Twelve single genes in a part of the Visium HD section NAT3, spots of 2 micrometers. A spot is
# drawn when it has at least one count of the gene.

source(here::here("analysis_pipeline", "paths.R"))
suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(reshape2))
suppressPackageStartupMessages(library(Umethod))

counts_matrix <- Read10X(file.path(visium_dir, "NAT3", "2um", "filtered_feature_bc_matrix"))

poaraq <- arrow::read_parquet(file.path(visium_dir, "NAT3", "2um", "spatial", "tissue_positions.parquet"))

seurat_object <- CreateImageData(
  counts_matrix = counts_matrix,
  poaraq = poaraq,
  markers = c("ADAMDEC1","COL1A1","LUM","CLDN7","EPCAM","KRT8","DERL3","MZB1","CD79A","OGN","PI16","GREM1")
)

MakeMarkerFacetFigure <- function(seurat_object,
                                  markers = c("ADAMDEC1","COL1A1","LUM","CLDN7","EPCAM","KRT8","DERL3","MZB1","CD79A","OGN","PI16","GREM1"),
                                  # crop box in fractions of the FULL image
                                  x_frac = c(0.1, 0.4),
                                  y_frac = c(0.1, 0.3),
                                  # enforce per-panel data-window ratio (dx:dy). 2 means 2:1
                                  dx_over_dy = 2,
                                  # scalebar
                                  capture_um = 6500,
                                  scalebar_um = 100,
                                  # aesthetics
                                  point_size = 0.1,
                                  scalebar_lwd = 3,
                                  facet_ncol = 3,
                                  strip_size = 30,
                                  # one color for every three genes
                                  gene_colors = c(rep("#E58700",3), rep("palevioletred4",3), rep("#B983FF",3), rep("#C99800",3))) {
  
  
  df_melt <- reshape2::melt(
    seurat_object@meta.data[, c(markers, "pxl_col_in_fullres", "pxl_row_in_fullres")],
    c("pxl_col_in_fullres", "pxl_row_in_fullres")
  )
  df_melt <- df_melt[df_melt$value != 0, , drop = FALSE]
  
  # full ranges (for fraction -> pixel and clamping)
  xlim_full <- range(df_melt$pxl_col_in_fullres, na.rm = TRUE)
  ylim_full <- range(df_melt$pxl_row_in_fullres, na.rm = TRUE)
  
  # fraction crop -> pixels
  x0 <- xlim_full[1] + x_frac[1] * diff(xlim_full)
  x1 <- xlim_full[1] + x_frac[2] * diff(xlim_full)
  y0 <- ylim_full[1] + y_frac[1] * diff(ylim_full)
  y1 <- ylim_full[1] + y_frac[2] * diff(ylim_full)
  
  # enforce dx:dy ratio by expanding the smaller dimension around center (then clamp to full range)
  xlim <- c(x0, x1)
  ylim <- c(y0, y1)
  dx <- diff(xlim); dy <- diff(ylim)
  cx <- mean(xlim); cy <- mean(ylim)
  
  target_dx <- dx_over_dy * dy
  target_dy <- dx / dx_over_dy
  
  if (dx < target_dx) {
    half_dx <- target_dx / 2
    xlim <- c(cx - half_dx, cx + half_dx)
  } else if (dy < target_dy) {
    half_dy <- target_dy / 2
    ylim <- c(cy - half_dy, cy + half_dy)
  }
  
  # clamp while keeping window size
  w <- diff(xlim)
  if (xlim[1] < xlim_full[1]) xlim <- c(xlim_full[1], xlim_full[1] + w)
  if (xlim[2] > xlim_full[2]) xlim <- c(xlim_full[2] - w, xlim_full[2])
  
  h <- diff(ylim)
  if (ylim[1] < ylim_full[1]) ylim <- c(ylim_full[1], ylim_full[1] + h)
  if (ylim[2] > ylim_full[2]) ylim <- c(ylim_full[2] - h, ylim_full[2])
  
  # crop data to final window
  df_plot <- df_melt[
    df_melt$pxl_col_in_fullres >= xlim[1] & df_melt$pxl_col_in_fullres <= xlim[2] &
      df_melt$pxl_row_in_fullres >= ylim[1] & df_melt$pxl_row_in_fullres <= ylim[2],
    , drop = FALSE
  ]
  
  # scalebar conversion (inside window; no padding)
  um_per_px <- capture_um / diff(xlim)
  bar_px <- scalebar_um / um_per_px
  # The bar is drawn as if the window were 6500 micrometers wide. This is its exact length, with
  # 0.273838 micrometers per pixel in NAT3.
  cat(sprintf("Scale bar in Figure 3 D: %.0f micrometers\n", bar_px * 0.273838))
  inset_x <- 0.02 * diff(xlim)
  inset_y <- 0.02 * diff(ylim)
  y_bar <- ylim[2] - inset_y
  
  # colors + stable facet order
  names(gene_colors) <- markers
  df_plot$variable <- factor(df_plot$variable, levels = markers)
  
  p <- ggplot(
    df_plot,
    aes(
      x = pxl_col_in_fullres,
      y = pxl_row_in_fullres,
      color = variable
      #alpha = 0.9 + 0.1 * value / max(value, na.rm = TRUE)
    )
  ) +
    geom_point(size = point_size) +
    annotate(
      "segment",
      x = xlim[2] - inset_x - bar_px,
      xend = xlim[2] - inset_x,
      y = y_bar, yend = y_bar,
      linewidth = scalebar_lwd,
      color = "black"
    ) +
    scale_color_manual(values = gene_colors, drop = FALSE) +
    scale_alpha(guide = "none") +
    scale_y_reverse(limits = c(ylim[2], ylim[1]), expand = c(0, 0)) +
    scale_x_continuous(limits = xlim, expand = c(0, 0)) +
    coord_fixed() +
    theme_void() +
    facet_wrap(~variable, ncol = facet_ncol) +
    theme(
      plot.background  = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white", color = NA),
      strip.text = element_text(color = "black", face = "bold", size = strip_size),
      strip.background = element_rect(fill = "white", color = NA),
      legend.position = "none",
      plot.margin = margin(0, 0, 0, 0)
    )
  
  list(
    plot = p,
    xlim = xlim,
    ylim = ylim,
    dx_over_dy = dx_over_dy,
    facet_ncol = facet_ncol,
    facet_nrow = ceiling(length(markers) / facet_ncol)
  )
}

res <- MakeMarkerFacetFigure(
  seurat_object,
  x_frac = c(0, 0.2),
  y_frac = c(0.6, 0.8),
  dx_over_dy = 3,
  scalebar_um = 500, point_size = 0.5
)

markersmap <- res$plot

W_in <- 21
H_in <- 21 / 2

ggsave(
  file.path(figures_dir, "Figure3D.png"),
  plot = markersmap,
  device = ragg::agg_png, dpi = 400,
  width = W_in,
  height = H_in,
  units = "in",
  limitsize = FALSE,
  bg = "white"
)

ggsave(
  file.path(figures_dir, "Figure3D.pdf"),
  plot = markersmap,
  device = cairo_pdf,
  width = W_in,
  height = H_in,
  units = "in",
  limitsize = FALSE,
  bg = "white"
)
