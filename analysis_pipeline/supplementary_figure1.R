# Supplementary Figure 1 ####
# Colon dataset (Lee et al.): U-score of every gene against its log2 fold change in a pseudobulk
# test (limma and voom, the counts summed for every patient), one panel for every cluster. Grey:
# no p-value below 0.05. Blue: only the pseudobulk test. Purple: also the U-method, without
# correction. Red: also the U-method, adjusted (Benjamini Hochberg). The two genes with the highest
# U-score are named, and the blue gene with the highest fold change.

source(here::here("analysis_pipeline", "paths.R"))
suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(Matrix))
suppressPackageStartupMessages(library(edgeR))
suppressPackageStartupMessages(library(limma))
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(Umethod))

seurat_Full <- readRDS(file.path(data_dir, "ColonSinglecellDataLeeForUmethodPaperFull.rds"))
levels(seurat_Full$CelltypeFull)[2] <- levels(seurat_Full$Celltype)[5] <- "Pericyte"
levels(seurat_Full$CelltypeFull)[4] <- levels(seurat_Full$Celltype)[8] <- "Monocyte/Granulocyte"
levels(seurat_Full$CelltypeFull)[5] <- levels(seurat_Full$Celltype)[9] <- "T-cell"
levels(seurat_Full$CelltypeFull)[6] <- levels(seurat_Full$Celltype)[10] <- "B cell"

# FindPseudoBulkMarkers ####

FindPseudoBulkMarkers <- function(
    seurat_obj,
    cluster_col = "Celltype",
    sample_col = "orig.ident",
    assay = "RNA",
    omitCluster = NULL,
    min_pairs = 3,
    min_count = 5,
    min_pseudobulk_samples = 2
) {

  # Validate inputs ####

  if (!inherits(seurat_obj, "Seurat")) {
    stop("seurat_obj must be a Seurat object.")
  }

  meta <- seurat_obj@meta.data

  if (!cluster_col %in% colnames(meta)) {
    stop("cluster_col was not found in seurat_obj@meta.data: ", cluster_col)
  }

  if (!sample_col %in% colnames(meta)) {
    stop("sample_col was not found in seurat_obj@meta.data: ", sample_col)
  }

  if (!assay %in% names(seurat_obj@assays)) {
    stop("Assay was not found in the Seurat object: ", assay)
  }

  counts <- tryCatch(
    GetAssayData(
      object = seurat_obj,
      assay = assay,
      layer = "counts"
    ),
    error = function(e) {
      GetAssayData(
        object = seurat_obj,
        assay = assay,
        slot = "counts"
      )
    }
  )

  if (nrow(counts) == 0 || ncol(counts) == 0) {
    stop("The selected assay contains no count data.")
  }

  meta <- meta[colnames(counts), , drop = FALSE]

  cluster_values <- as.character(meta[[cluster_col]])
  sample_values <- as.character(meta[[sample_col]])

  valid_cells <- !is.na(cluster_values) &
    nzchar(cluster_values) &
    !is.na(sample_values) &
    nzchar(sample_values)

  if (!is.null(omitCluster)) {
    valid_cells <- valid_cells & !cluster_values %in% omitCluster
  }

  counts <- counts[, valid_cells, drop = FALSE]
  meta <- meta[valid_cells, , drop = FALSE]

  cluster_values <- as.character(meta[[cluster_col]])
  sample_values <- as.character(meta[[sample_col]])

  if (is.factor(seurat_obj[[cluster_col]][, 1])) {
    cluster_levels <- levels(seurat_obj[[cluster_col]][, 1])
  } else {
    cluster_levels <- unique(as.character(seurat_obj[[cluster_col]][, 1]))
  }

  if (!is.null(omitCluster)) {
    cluster_levels <- setdiff(cluster_levels, omitCluster)
  }

  cluster_levels <- cluster_levels[
    cluster_levels %in% unique(cluster_values)
  ]

  sample_levels <- unique(sample_values)

  if (length(cluster_levels) < 2) {
    stop("At least two non-omitted clusters are required.")
  }

  if (length(sample_levels) < min_pairs) {
    stop(
      "Fewer than ",
      min_pairs,
      " pseudobulk samples were found in ",
      sample_col,
      "."
    )
  }

  results <- vector("list", length(cluster_levels))
  names(results) <- cluster_levels

  # Test each cluster against all other retained clusters ####

  for (cl in cluster_levels) {

    target_columns <- list()
    other_columns <- list()
    retained_samples <- character(0)

    for (sample_id in sample_levels) {

      sample_cells <- rownames(meta)[
        sample_values == sample_id
      ]

      target_cells <- rownames(meta)[
        sample_values == sample_id &
          cluster_values == cl
      ]

      other_cells <- setdiff(
        sample_cells,
        target_cells
      )

      if (length(target_cells) == 0 || length(other_cells) == 0) {
        next
      }

      target_counts <- Matrix::rowSums(
        counts[, target_cells, drop = FALSE]
      )

      other_counts <- Matrix::rowSums(
        counts[, other_cells, drop = FALSE]
      )

      if (sum(target_counts) <= 0 || sum(other_counts) <= 0) {
        next
      }

      target_columns[[sample_id]] <- target_counts
      other_columns[[sample_id]] <- other_counts
      retained_samples <- c(retained_samples, sample_id)
    }

    retained_samples <- unique(retained_samples)

    if (length(retained_samples) < min_pairs) {
      warning(
        "Skipping cluster '",
        cl,
        "': only ",
        length(retained_samples),
        " samples contained both target and comparison cells."
      )
      next
    }

    # Build paired sample-by-group pseudobulk matrix

    pb_columns <- vector(
      "list",
      length(retained_samples) * 2
    )

    pb_sample <- character(length(pb_columns))
    pb_group <- character(length(pb_columns))
    pb_names <- character(length(pb_columns))

    column_index <- 1L

    for (sample_id in retained_samples) {

      pb_columns[[column_index]] <- other_columns[[sample_id]]
      pb_sample[column_index] <- sample_id
      pb_group[column_index] <- "Other"
      pb_names[column_index] <- paste0(sample_id, "__Other")

      column_index <- column_index + 1L

      pb_columns[[column_index]] <- target_columns[[sample_id]]
      pb_sample[column_index] <- sample_id
      pb_group[column_index] <- "Target"
      pb_names[column_index] <- paste0(sample_id, "__Target")

      column_index <- column_index + 1L
    }

    pb_counts <- do.call(
      cbind,
      pb_columns
    )

    rownames(pb_counts) <- rownames(counts)
    colnames(pb_counts) <- make.unique(pb_names)

    storage.mode(pb_counts) <- "numeric"

    # Remove genes with insufficient pseudobulk counts

    keep_gene <- rowSums(
      pb_counts >= min_count
    ) >= min_pseudobulk_samples

    keep_gene <- keep_gene &
      is.finite(rowSums(pb_counts)) &
      rowSums(pb_counts) > 0

    if (sum(keep_gene) < 2) {
      warning(
        "Skipping cluster '",
        cl,
        "': too few genes passed the pseudobulk count filter."
      )
      next
    }

    pb_counts_filtered <- pb_counts[
      keep_gene,
      ,
      drop = FALSE
    ]

    # Fit paired limma-voom model

    sample_factor <- factor(
      pb_sample,
      levels = retained_samples
    )

    group_factor <- factor(
      pb_group,
      levels = c("Other", "Target")
    )

    design <- model.matrix(
      ~ sample_factor + group_factor
    )

    coefficient_name <- "group_factorTarget"

    if (!coefficient_name %in% colnames(design)) {
      stop(
        "The Target versus Other coefficient could not be constructed for cluster: ",
        cl
      )
    }

    dge <- edgeR::DGEList(
      counts = pb_counts_filtered
    )

    dge <- edgeR::normLibSizes(
      dge,
      method = "TMM"
    )

    voom_object <- limma::voom(
      counts = dge,
      design = design,
      plot = FALSE
    )

    fit <- limma::lmFit(
      object = voom_object,
      design = design
    )

    fit <- limma::eBayes(
      fit
    )

    result_table <- limma::topTable(
      fit = fit,
      coef = coefficient_name,
      number = Inf,
      adjust.method = "BH",
      sort.by = "none"
    )

    result_table$gene <- rownames(result_table)

    results[[cl]] <- data.frame(
      gene = result_table$gene,
      cluster = cl,
      avg_log2FC = result_table$logFC,
      p_val = result_table$P.Value,
      p_val_adj = result_table$adj.P.Val,
      n_samples = length(retained_samples),
      stringsAsFactors = FALSE
    )
  }

  results <- results[
    !vapply(
      results,
      is.null,
      logical(1)
    )
  ]

  if (length(results) == 0) {
    stop("No clusters produced valid pseudobulk differential-expression results.")
  }

  result_df <- do.call(
    rbind,
    results
  )

  rownames(result_df) <- NULL

  result_df$cluster <- factor(
    result_df$cluster,
    levels = cluster_levels
  )

  result_df
}

# PlotUvsPseudoBulk ####

PlotUvsPseudoBulk <- function(
    seurat_obj,
    sample_col = "orig.ident",
    omitCluster = NULL,
    Uscore = 0.2,
    n = 5,
    group_by = "Celltype",
    assay = "RNA",
    label_top_u = 2,
    label_top_pseudobulk = 1,
    facet_scales = "free",
    min_pairs = 3,
    min_count = 5,
    min_pseudobulk_samples = 2,
    x_offset_frac = 0.12,
    y_offset_frac = 0.08,
    min_y_gap_frac = 0.07,
    min_y_gap_floor = 0.45
) {

  # Validate plotting inputs ####

  if (!group_by %in% colnames(seurat_obj@meta.data)) {
    stop("group_by was not found in seurat_obj@meta.data: ", group_by)
  }

  if (!sample_col %in% colnames(seurat_obj@meta.data)) {
    stop("sample_col was not found in seurat_obj@meta.data: ", sample_col)
  }

  Idents(seurat_obj) <- group_by

  # Run patient-level pseudobulk analysis ####

  markers <- FindPseudoBulkMarkers(
    seurat_obj = seurat_obj,
    cluster_col = group_by,
    sample_col = sample_col,
    assay = assay,
    omitCluster = omitCluster,
    min_pairs = min_pairs,
    min_count = min_count,
    min_pseudobulk_samples = min_pseudobulk_samples
  )

  # Run U-method with raw and BH-adjusted p-values ####

  U_raw <- FindUniqueMarkers(
    obj = seurat_obj,
    group_by = group_by,
    method = "none",
    Uscore = Uscore,
    omitCluster = omitCluster,
    n = n
  )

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

  required_pb <- c(
    "gene",
    "cluster",
    "avg_log2FC",
    "p_val_adj"
  )

  if (!all(required_u_raw %in% colnames(U_raw$gene_list_long))) {
    stop(
      "U_raw$gene_list_long must contain: ",
      paste(required_u_raw, collapse = ", ")
    )
  }

  if (!all(required_u_bh %in% colnames(U_BH$gene_list_long))) {
    stop(
      "U_BH$gene_list_long must contain: ",
      paste(required_u_bh, collapse = ", ")
    )
  }

  if (!all(required_pb %in% colnames(markers))) {
    stop(
      "Pseudobulk results must contain: ",
      paste(required_pb, collapse = ", ")
    )
  }

  # Standardize and merge result tables ####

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

  u_raw$gene <- as.character(u_raw$gene)
  u_raw$cluster <- as.character(u_raw$cluster)

  u_bh$gene <- as.character(u_bh$gene)
  u_bh$cluster <- as.character(u_bh$cluster)

  markers$gene <- as.character(markers$gene)
  markers$cluster <- as.character(markers$cluster)

  u <- merge(
    u_raw,
    u_bh,
    by = c("gene", "cluster"),
    all = FALSE,
    sort = FALSE
  )

  m <- merge(
    u,
    markers,
    by = c("gene", "cluster"),
    all = FALSE,
    sort = FALSE
  )

  if (nrow(m) == 0) {
    stop(
      "No matching gene-cluster rows were found between the U-method ",
      "and pseudobulk results."
    )
  }

  # Preserve cluster order ####

  cluster_values <- seurat_obj[[group_by]][, 1]

  if (is.factor(cluster_values)) {
    cluster_levels <- levels(cluster_values)
  } else {
    cluster_levels <- unique(as.character(cluster_values))
  }

  if (!is.null(omitCluster)) {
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

  # Define significance groups ####

  m$Group <- "Neither"

  m$Group[
    !is.na(m$p_val_adj) &
      m$p_val_adj < 0.05 &
      (is.na(m$p.U) | m$p.U >= 0.05)
  ] <- "Pseudobulk only"

  m$Group[
    !is.na(m$p_val_adj) &
      m$p_val_adj < 0.05 &
      !is.na(m$p.U) &
      m$p.U < 0.05
  ] <- "Pseudobulk + U (raw)"

  m$Group[
    !is.na(m$p_val_adj) &
      m$p_val_adj < 0.05 &
      !is.na(m$adj.p.U) &
      m$adj.p.U < 0.05
  ] <- "Pseudobulk + U (BH)"

  legend_order <- c(
    "Neither",
    "Pseudobulk only",
    "Pseudobulk + U (raw)",
    "Pseudobulk + U (BH)"
  )

  m$Group <- factor(
    m$Group,
    levels = legend_order
  )

  # Select labels ####

  labels_list <- vector(
    "list",
    length(cluster_levels)
  )

  names(labels_list) <- cluster_levels

  for (cl in cluster_levels) {

    d <- m[
      !is.na(m$cluster) &
        as.character(m$cluster) == cl,
      ,
      drop = FALSE
    ]

    if (nrow(d) == 0) {
      next
    }

    label_blocks <- list()

    if (label_top_u > 0) {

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

      if (nrow(d_u) > 0) {
        label_blocks[[length(label_blocks) + 1L]] <- d_u
      }
    }

    if (label_top_pseudobulk > 0) {

      d_pb <- d[
        !is.na(d$Group) &
          d$Group == "Pseudobulk only",
        ,
        drop = FALSE
      ]

      if (nrow(d_pb) > 0) {

        d_pb <- d_pb[
          order(
            d_pb$avg_log2FC,
            decreasing = TRUE,
            na.last = NA
          ),
          ,
          drop = FALSE
        ]

        d_pb <- head(
          d_pb,
          label_top_pseudobulk
        )

        label_blocks[[length(label_blocks) + 1L]] <- d_pb
      }
    }

    if (length(label_blocks) == 0) {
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

  if (length(labels_list) > 0) {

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

    # Position labels separately in each facet

    for (cl in cluster_levels) {

      d <- m[
        !is.na(m$cluster) &
          as.character(m$cluster) == cl,
        ,
        drop = FALSE
      ]

      idx <- which(
        !is.na(labels_df$cluster) &
          as.character(labels_df$cluster) == cl
      )

      if (nrow(d) == 0 || length(idx) == 0) {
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

      if (!is.finite(x_width) || x_width == 0) {
        x_width <- 1
      }

      if (!is.finite(y_width) || y_width == 0) {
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

      if (length(label_order) > 1) {

        for (k in 2:length(label_order)) {

          previous_index <- label_order[k - 1]
          current_index <- label_order[k]

          minimum_allowed <- y_adjusted[
            previous_index
          ] + min_gap

          if (y_adjusted[current_index] < minimum_allowed) {
            y_adjusted[current_index] <- minimum_allowed
          }
        }
      }

      labels_df$x_label[idx] <- x_desired
      labels_df$y_label[idx] <- y_adjusted
    }

  } else {

    labels_df <- NULL
  }

  # Control point overlay order independently from legend order ####

  draw_order <- c(
    "Pseudobulk + U (raw)",
    "Pseudobulk + U (BH)",
    "Pseudobulk only",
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
    "Pseudobulk only" = "dodgerblue3",
    "Pseudobulk + U (raw)" = "mediumpurple3",
    "Pseudobulk + U (BH)" = "orangered3"
  )

  # Build plot ####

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

  if (!is.null(labels_df) && nrow(labels_df) > 0) {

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
      y = "Patient-level pseudobulk log2 fold change (expression magnitude)",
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

# Supplementary Figure 1 ####

supplementary_pseudobulk_plot <- PlotUvsPseudoBulk(
  seurat_obj = seurat_Full,
  sample_col = "orig.ident",
  group_by = "Celltype",
  omitCluster = c("Stroma Else", "Small immune/Neuron"),
  Uscore = 0.2,
  n = 5
)

ggsave(file.path(figures_dir, "SupFigure1.png"), supplementary_pseudobulk_plot, width = 25, height = 8, units = "in", bg = "white", dpi = 300, limitsize = FALSE)
ggsave(file.path(figures_dir, "SupFigure1.pdf"), supplementary_pseudobulk_plot, width = 25, height = 8, units = "in", bg = "white", dpi = 300, limitsize = FALSE)
