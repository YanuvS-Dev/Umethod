# Figure 1, panel I ####
# Colon dataset (Lee et al.): U-score of every gene against its log2 fold change in the Wilcoxon
# test, one panel for every cluster. Grey: no p-value below 0.05. Blue: only the Wilcoxon test.
# Purple: also the U-method, without correction. Red: also the U-method, adjusted (Benjamini
# Hochberg). The two genes with the highest U-score are named, and the blue gene with the highest
# fold change.

source(here::here("analysis_pipeline", "paths.R"))
suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(Umethod))

seurat_Full <- readRDS(file.path(data_dir, "ColonSinglecellDataLeeForUmethodPaperFull.rds"))
levels(seurat_Full$CelltypeFull)[2] <- levels(seurat_Full$Celltype)[5] <- "Pericyte"
levels(seurat_Full$CelltypeFull)[4] <- levels(seurat_Full$Celltype)[8] <- "Monocyte/Granulocyte"
levels(seurat_Full$CelltypeFull)[5] <- levels(seurat_Full$Celltype)[9] <- "T-cell"
levels(seurat_Full$CelltypeFull)[6] <- levels(seurat_Full$Celltype)[10] <- "B cell"

# PlotUvsWilcox ####

PlotUvsWilcox <- function(
    seurat_obj,
    omitCluster = NULL,
    Uscore = 0.2,
    n = 5,
    group_by = "Celltype",
    label_top_u = 2,
    label_top_wilcox = 1,
    facet_scales = "free",
    x_offset_frac = 0.12,
    y_offset_frac = 0.08,
    min_y_gap_frac = 0.07,
    min_y_gap_floor = 0.45
) {

  Idents(seurat_obj) <- group_by

  # Run Wilcoxon without prefiltering by effect size, detection rate,
  # or adjusted p-value, so the "Neither" group remains represented.
  markers <- FindAllMarkers(
    object = seurat_obj,
    assay = "RNA",
    group.by = group_by,
    only.pos = TRUE,
    test.use = "wilcox",
    logfc.threshold = 0,
    min.pct = 0,
    return.thresh = Inf
  )

  # U-method results with raw p-values.
  U_raw <- FindUniqueMarkers(
    obj = seurat_obj,
    group_by = group_by,
    method = "none",
    Uscore = Uscore,
    omitCluster = omitCluster,
    n = n
  )

  # U-method results with BH-adjusted p-values.
  U_BH <- FindUniqueMarkers(
    obj = seurat_obj,
    group_by = group_by,
    method = "BH",
    Uscore = Uscore,
    omitCluster = omitCluster,
    n = n
  )

  required_u_raw <- c(
    "Gene",
    "Cluster",
    "Uscore",
    "p.value"
  )

  required_u_bh <- c(
    "Gene",
    "Cluster",
    "adj.p.value"
  )

  required_wilcox <- c(
    "gene",
    "cluster",
    "avg_log2FC",
    "p_val_adj"
  )

  if(!all(required_u_raw %in% colnames(U_raw$gene_list_long))){
    stop(
      "U_raw$gene_list_long must contain: ",
      paste(required_u_raw, collapse = ", ")
    )
  }

  if(!all(required_u_bh %in% colnames(U_BH$gene_list_long))){
    stop(
      "U_BH$gene_list_long must contain: ",
      paste(required_u_bh, collapse = ", ")
    )
  }

  if(!all(required_wilcox %in% colnames(markers))){
    stop(
      "Wilcoxon results must contain: ",
      paste(required_wilcox, collapse = ", ")
    )
  }

  # Standardize U-method raw-results table.
  u_raw <- U_raw$gene_list_long[
    ,
    required_u_raw,
    drop = FALSE
  ]

  colnames(u_raw) <- c(
    "gene",
    "cluster",
    "Uscore",
    "p.U"
  )

  # Standardize U-method BH-results table.
  u_bh <- U_BH$gene_list_long[
    ,
    required_u_bh,
    drop = FALSE
  ]

  colnames(u_bh) <- c(
    "gene",
    "cluster",
    "adj.p.U"
  )

  # Merge raw and adjusted U-method results.
  u <- merge(
    u_raw,
    u_bh,
    by = c("gene", "cluster"),
    all = FALSE,
    sort = FALSE
  )

  # Standardize Wilcoxon table.
  w <- markers[
    ,
    required_wilcox,
    drop = FALSE
  ]

  w$cluster <- as.character(w$cluster)
  u$cluster <- as.character(u$cluster)

  # Merge U-method and Wilcoxon results.
  m <- merge(
    u,
    w,
    by = c("gene", "cluster"),
    all = FALSE,
    sort = FALSE
  )

  if(nrow(m) == 0){
    stop(
      "No matching gene-cluster rows were found between ",
      "the U-method and Wilcoxon results."
    )
  }

  # Preserve cluster order from the Seurat metadata.
  cluster_values <- seurat_obj[[group_by]][, 1]

  if(is.factor(cluster_values)){

    cluster_levels <- levels(cluster_values)

  }else{

    cluster_levels <- unique(
      as.character(cluster_values)
    )
  }

  if(!is.null(omitCluster)){

    cluster_levels <- setdiff(
      cluster_levels,
      omitCluster
    )
  }

  cluster_levels <- cluster_levels[
    cluster_levels %in% unique(m$cluster)
  ]

  m$cluster <- factor(
    m$cluster,
    levels = cluster_levels
  )

  # Define significance groups.
  #
  # Genes with BH-adjusted U significance are also raw-U significant,
  # so the stricter BH group is assigned last.
  m$Group <- "Neither"

  m$Group[
    m$p_val_adj < 0.05 &
      m$p.U >= 0.05
  ] <- "Wilcoxon only"

  m$Group[
    m$p_val_adj < 0.05 &
      m$p.U < 0.05
  ] <- "Wilcoxon + U (raw)"

  m$Group[
    m$p_val_adj < 0.05 &
      m$adj.p.U < 0.05
  ] <- "Wilcoxon + U (BH)"

  legend_order <- c(
    "Neither",
    "Wilcoxon only",
    "Wilcoxon + U (raw)",
    "Wilcoxon + U (BH)"
  )

  m$Group <- factor(
    m$Group,
    levels = legend_order
  )

  # Select marker labels within each cluster:
  # 1. Top genes ranked by U-score.
  # 2. Top Wilcoxon-only genes ranked by avg_log2FC.
  labels_list <- vector(
    "list",
    length(cluster_levels)
  )

  names(labels_list) <- cluster_levels

  for(cl in cluster_levels){

    d <- m[
      !is.na(m$cluster) &
        m$cluster == cl,
      ,
      drop = FALSE
    ]

    if(nrow(d) == 0){
      next
    }

    label_blocks <- list()

    if(label_top_u > 0){

      d_u <- d[
        order(
          d$Uscore,
          decreasing = TRUE,
          na.last = NA
        ),
        ,
        drop = FALSE
      ]

      d_u <- head(
        d_u,
        label_top_u
      )

      if(nrow(d_u) > 0){
        label_blocks[[length(label_blocks) + 1]] <- d_u
      }
    }

    if(label_top_wilcox > 0){

      d_wilcox <- d[
        !is.na(d$Group) &
          d$Group == "Wilcoxon only",
        ,
        drop = FALSE
      ]

      if(nrow(d_wilcox) > 0){

        d_wilcox <- d_wilcox[
          order(
            d_wilcox$avg_log2FC,
            decreasing = TRUE,
            na.last = NA
          ),
          ,
          drop = FALSE
        ]

        d_wilcox <- head(
          d_wilcox,
          label_top_wilcox
        )

        label_blocks[[length(label_blocks) + 1]] <- d_wilcox
      }
    }

    if(length(label_blocks) == 0){
      next
    }

    labels_cluster <- do.call(
      rbind,
      label_blocks
    )

    labels_cluster <- labels_cluster[
      !duplicated(labels_cluster$gene),
      ,
      drop = FALSE
    ]

    labels_list[[cl]] <- labels_cluster
  }

  labels_list <- labels_list[
    !vapply(
      labels_list,
      is.null,
      logical(1)
    )
  ]

  if(length(labels_list) > 0){

    labels_df <- do.call(
      rbind,
      labels_list
    )

    rownames(labels_df) <- NULL

    labels_df$cluster <- factor(
      as.character(labels_df$cluster),
      levels = cluster_levels
    )

    labels_df$x_label <- NA_real_
    labels_df$y_label <- NA_real_

    # Calculate label positions independently within each facet.
    for(cl in cluster_levels){

      d <- m[
        !is.na(m$cluster) &
          m$cluster == cl,
        ,
        drop = FALSE
      ]

      idx <- which(
        !is.na(labels_df$cluster) &
          labels_df$cluster == cl
      )

      if(nrow(d) == 0 || length(idx) == 0){
        next
      }

      x_range <- range(
        d$Uscore,
        na.rm = TRUE
      )

      y_range <- range(
        d$avg_log2FC,
        na.rm = TRUE
      )

      x_width <- diff(x_range)
      y_width <- diff(y_range)

      if(!is.finite(x_width) || x_width == 0){
        x_width <- 1
      }

      if(!is.finite(y_width) || y_width == 0){
        y_width <- 1
      }

      dx <- max(
        x_width * x_offset_frac,
        0.05
      )

      dy <- max(
        y_width * y_offset_frac,
        0.25
      )

      local_labels <- labels_df[
        idx,
        ,
        drop = FALSE
      ]

      x_desired <- local_labels$Uscore + dx
      y_desired <- local_labels$avg_log2FC + dy

      min_gap <- max(
        y_width * min_y_gap_frac,
        min_y_gap_floor
      )

      label_order <- order(
        y_desired
      )

      y_adjusted <- y_desired

      if(length(label_order) > 1){

        for(k in 2:length(label_order)){

          previous_index <- label_order[k - 1]
          current_index <- label_order[k]

          minimum_allowed <- y_adjusted[
            previous_index
          ] + min_gap

          if(y_adjusted[current_index] < minimum_allowed){

            y_adjusted[current_index] <- minimum_allowed
          }
        }
      }

      labels_df$x_label[idx] <- x_desired
      labels_df$y_label[idx] <- y_adjusted
    }

  }else{

    labels_df <- NULL
  }

  # Plot colored points first and gray points last.
  # This controls point overlap without changing the legend order.
  draw_order <- c(
    "Wilcoxon + U (raw)",
    "Wilcoxon + U (BH)",
    "Wilcoxon only",
    "Neither"
  )

  m$DrawOrder <- match(
    as.character(m$Group),
    draw_order
  )

  m <- m[
    order(
      m$DrawOrder,
      na.last = TRUE
    ),
    ,
    drop = FALSE
  ]

  group_colors <- c(
    "Neither" = "grey75",
    "Wilcoxon only" = "dodgerblue3",
    "Wilcoxon + U (BH)" = "orangered3",
    "Wilcoxon + U (raw)" = "mediumpurple3"
  )

  p <- ggplot(
    m,
    aes(
      x = Uscore,
      y = avg_log2FC,
      color = Group
    )
  ) +
    geom_point(
      size = 0.8,
      alpha = 0.7,
      shape = 16
    ) +
    geom_vline(
      xintercept = Uscore,
      linetype = "dashed",
      color = "grey20"
    ) +
    geom_hline(
      yintercept = 0,
      linetype = "dashed",
      color = "grey65"
    )

  if(!is.null(labels_df) && nrow(labels_df) > 0){

    p <- p +
      geom_segment(
        data = labels_df,
        aes(
          x = Uscore,
          y = avg_log2FC,
          xend = x_label,
          yend = y_label,
          color = Group
        ),
        inherit.aes = FALSE,
        linewidth = 0.3,
        show.legend = FALSE,
        na.rm = TRUE
      ) +
      geom_text(
        data = labels_df,
        aes(
          x = x_label,
          y = y_label,
          label = gene,
          color = Group
        ),
        inherit.aes = FALSE,
        size = 4,
        fontface = "bold",
        hjust = 0,
        show.legend = FALSE,
        na.rm = TRUE
      )
  }

  p <- p +
    facet_wrap(
      ~cluster,
      ncol = 6,
      scales = facet_scales
    ) +
    scale_color_manual(
      values = group_colors,
      breaks = legend_order,
      drop = FALSE
    ) +
    scale_x_continuous(
      expand = expansion(
        mult = c(0.03, 0.22)
      )
    ) +
    scale_y_continuous(
      expand = expansion(
        mult = c(0.04, 0.16)
      )
    ) +
    coord_cartesian(
      clip = "off"
    ) +
    labs(
      x = "U-score = P_in - max(P_out) (detection consistency)",
      y = "Average log2 fold change (expression magnitude)",
      color = NULL
    ) +
    theme_bw(
      base_size = 16
    ) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),

      strip.background = element_rect(
        fill = "grey90"
      ),
      strip.text = element_text(
        face = "bold",
        size = 14
      ),

      axis.title = element_text(
        size = 18
      ),
      axis.text = element_text(
        size = 13
      ),

      legend.position = "top",
      legend.text = element_text(
        size = 15
      ),

      panel.spacing = grid::unit(
        0.8,
        "lines"
      ),

      plot.margin = margin(
        5.5,
        35,
        5.5,
        5.5
      )
    ) +
    guides(
      color = guide_legend(
        override.aes = list(
          size = 4,
          alpha = 1
        )
      )
    )

  return(p)
}

# Figure 1I ####

p_colon <- PlotUvsWilcox(
  seurat_obj = seurat_Full,
  omitCluster = c(
    "Stroma Else",
    "Small immune/Neuron"
  ),
  Uscore = 0.2,
  n = 5,
  group_by = "Celltype"
)

ggsave(file.path(figures_dir, "Figure1I.png"), p_colon, width = 25, height = 8, units = "in", bg = "white", dpi = 300, limitsize = FALSE)
ggsave(file.path(figures_dir, "Figure1I.pdf"), p_colon, width = 25, height = 8, units = "in", bg = "white", dpi = 300, limitsize = FALSE)
