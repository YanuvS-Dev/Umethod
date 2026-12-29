# Supplementary Figure 5 and Supplementary Table 3 ####
# Which signatures are found close to the epithelium of the colon, in five Visium HD sections
# (spots of 8 micrometers). The epithelial area is a cluster of the k-means clustering of the Loupe
# Browser (files in Kmeans2Files). RR is the share of the spots with only this signature within a
# radius of 200 pixels of the area, divided by the same share outside of it.
# Writes output_figures/AreaAnalysisAllRROutputs.csv (Supplementary Table 3).

source(here::here("analysis_pipeline", "paths.R"))
suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(cowplot))
suppressPackageStartupMessages(library(Umethod))

colon_gene_set <- as.matrix(read.csv(here::here("analysis_pipeline", "gene_lists", "colon.csv"), check.names = FALSE, colClasses = "character"))

plot_rr_horizontal <- function(
    rr_all,
    nat_label = "NAT",
    crc_label = "CRC"
) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required.")
  }
  
  df <- rr_all
  ## NAT above CRC
  df$NormalTumor <- factor(df$NormalTumor, levels = c( "CRC","NAT"))
  df$cluster     <- as.factor(df$cluster)
  
  ## - order clusters by NAT median logRR, epithelial on top -
  nat_df <- df[df$NormalTumor == nat_label & is.finite(df$logRR), ]
  nat_clusters <- levels(df$cluster)
  nat_med <- sapply(nat_clusters, function(cl) {
    vals <- nat_df$logRR[nat_df$cluster == cl]
    if (length(vals)) median(vals, na.rm = TRUE) else NA
  })
  nat_med <- nat_med[!is.na(nat_med)]
  ord     <- order(nat_med, decreasing = TRUE)
  cl_order <- names(nat_med)[ord]
  df$cluster <- factor(df$cluster, levels = rev(cl_order))
  
  ## - x scale, reversed, +/- 0.01 -
  logRR_vals <- df$logRR[is.finite(df$logRR)]
  min_log <- min(logRR_vals)
  max_log <- max(logRR_vals)
  x_min_ext <- min_log - 0.01
  x_max_ext <- max_log + 0.01
  
  ticks  <- c(min_log, 0, max_log)
  tick_labels <- paste0("RR = ", sprintf("%.2f", exp(ticks)))
  
  pos_dodge <- ggplot2::position_dodge(width = 0.55)
  box_width <- 0.35
  
  ## - base plot: boxes, points, legend, axes -
  p_base <- ggplot2::ggplot(
    df,
    ggplot2::aes(x = logRR, y = cluster, fill = NormalTumor)
  ) +
    ggplot2::geom_boxplot(
      position      = pos_dodge,
      width         = box_width,
      outlier.shape = NA
    ) +
    ggplot2::geom_point(
      position    = pos_dodge,
      size        = 1.3,
      shape       = 21,
      colour      = "black",
      stroke      = 0.25,
      show.legend = FALSE
    ) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed") +
    ggplot2::scale_x_reverse(
      limits = c(x_max_ext, x_min_ext),
      breaks = ticks,
      labels = tick_labels
    ) +
    ggplot2::scale_y_discrete(
      expand = ggplot2::expansion(mult = c(0.05, 0.05))
    ) +
    ggplot2::scale_fill_manual(
      values = c(
        CRC = "darksalmon",
        NAT = "darkslategray3"
      ),
      breaks = c("NAT", "CRC"),
      labels = c("NAT", "CRC"),
      guide  = ggplot2::guide_legend(
        direction      = "vertical",
        reverse        = FALSE,
        keyheight      = ggplot2::unit(0.75, "lines"),
        label.position = "right"
      )
    ) +
    ggplot2::labs(
      x = "-log(RR)",
      y = "Cluster",
      fill = ""
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      axis.title   = ggplot2::element_text(size = 20),
      axis.text    = ggplot2::element_text(size = 15,colour = "black"),
      axis.ticks.y = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_blank(),
      panel.grid.minor   = ggplot2::element_blank(),
      plot.margin  = ggplot2::margin(t = 40, r = 10, b = 8, l = 10),
      legend.direction = "vertical"
    ) +
    ggplot2::coord_cartesian(clip = "off")
  
  ## position legend horizontally at RR=1 line
  frac_zero <- (x_max_ext - 0) / (x_max_ext - x_min_ext)
  p_base <- p_base + ggplot2::theme(
    legend.position     = c(frac_zero, 1.02),
    legend.justification = c(0.5, 0)
  )
  
  ## - compute box geometry & baselines only -
  pb   <- ggplot2::ggplot_build(p_base)
  boxd <- pb$data[[1]]   # first layer is geom_boxplot
  
  base_list  <- list()
  
  if (nrow(boxd) > 0) {
    cl_ids <- sort(unique(round(boxd$y)))   # integer positions for clusters
    
    j <- 1L
    while (j <= length(cl_ids)) {
      ci <- cl_ids[j]
      ## one baseline per cluster slightly below the pair of boxes
      base_y <- ci - 0.45
      base_list[[length(base_list) + 1L]] <- data.frame(
        x    = x_max_ext,
        xend = x_min_ext,
        y    = base_y,
        yend = base_y
      )
      j <- j + 1L
    }
  }
  
  base_df <- if (length(base_list)) do.call(rbind, base_list) else NULL
  
  ## - add baselines -
  p <- p_base
  if (!is.null(base_df) && nrow(base_df) > 0) {
    p <- p +
      ggplot2::geom_segment(
        data = base_df,
        ggplot2::aes(x = x, y = y, xend = xend, yend = yend),
        inherit.aes = FALSE,
        colour      = "grey85",
        linewidth   = 0.6
      )
  }
  
  ## - gradient arrows and labels above panel -
  arrow_n <- 80L
  col_fun_pos <- grDevices::colorRampPalette(c("#f7f7f7", "#d73027"))
  col_fun_neg <- grDevices::colorRampPalette(c("#f7f7f7", "#bdbdbd"))
  
  cols_inside  <- col_fun_pos(arrow_n)
  cols_outside <- col_fun_neg(arrow_n)
  
  xs_inside   <- seq(0, max_log, length.out = arrow_n + 1L)
  xs_outside  <- seq(0, min_log, length.out = arrow_n + 1L)
  
  seg_inside <- data.frame(
    x    = xs_inside[-(arrow_n + 1L)],
    xend = xs_inside[-1L],
    y    = Inf, yend = Inf,
    col  = cols_inside
  )
  seg_outside <- data.frame(
    x    = xs_outside[-(arrow_n + 1L)],
    xend = xs_outside[-1L],
    y    = Inf, yend = Inf,
    col  = cols_outside
  )
  
  p <- p +
    ggplot2::geom_segment(
      data = seg_inside,
      ggplot2::aes(x = x, xend = xend, y = y, yend = yend, colour = col),
      inherit.aes = FALSE,
      lineend     = "round",
      linewidth   = 4
    ) +
    ggplot2::geom_segment(
      data = seg_outside,
      ggplot2::aes(x = x, xend = xend, y = y, yend = yend, colour = col),
      inherit.aes = FALSE,
      lineend     = "round",
      linewidth   = 4
    ) +
    ggplot2::scale_colour_identity(guide = "none")
  
  p <- p +
    ggplot2::annotate(
      "text",
      x = max_log / 2,
      y = Inf,
      label = "Enriched Inside area",
      hjust = 0.5,
      vjust = -1.4,
      size  = 4,
      fontface = "bold",
      colour   = "black"
    ) +
    ggplot2::annotate(
      "text",
      x = min_log / 2,
      y = Inf,
      label = "Enriched Outside area",
      hjust = 0.5,
      vjust = -1.4,
      size  = 4,
      fontface = "bold",
      colour   = "black"
    )
  
  p
}

build_radius_panel <- function(res_multi, sample_ids = NULL, ncols = 5) {
  if (!requireNamespace("cowplot", quietly = TRUE)) {
    stop("Package 'cowplot' is required. Please install it first.")
  }
  
  if (is.null(res_multi$per_sample)) {
    stop("res_multi$per_sample not found. Did you run run_area_rr_multi_samples() ?")
  }
  
  per_sample <- res_multi$per_sample
  all_samples <- names(per_sample)
  
  ## if user did not specify sample_ids, use the first up to ncols samples
  if (is.null(sample_ids)) {
    sample_ids <- all_samples
  }
  
  ## keep only existing samples
  sample_ids <- intersect(sample_ids, all_samples)
  if (length(sample_ids) == 0L) {
    stop("No matching sample IDs found in res_multi$per_sample.")
  }
  
  ## restrict to at most ncols
  sample_ids <- sample_ids[seq_len(min(length(sample_ids), ncols))]
  
  ## collect radius plots (inside vs outside area) for those samples
  plot_list <- lapply(sample_ids, function(sid) {
    x <- per_sample[[sid]]
    if (is.null(x$area_res$radius_plot)) {
      stop("No radius_plot in res_multi$per_sample[['", sid, "']]$area_res")
    }
    x$area_res$radius_plot
  })
  
  ## one row, length(sample_ids) columns
  panel <- cowplot::plot_grid(
    plotlist = plot_list,
    nrow     = 1
  )
  
  ## keep the list of sample IDs as an attribute (handy later)
  attr(panel, "sample_ids") <- sample_ids
  
  panel
}

panelify_plot <- function(p, title, title_size = 26) {
  p +
    ggplot2::ggtitle(title) +
    ggplot2::theme(
      legend.position = "none",
      plot.title = ggplot2::element_text(
        hjust = 0.5, vjust = 0.6,
        face = "bold", size = title_size
      ),
      plot.margin = ggplot2::margin(t = 4, r = 3, b = 3, l = 3)
    )
}

## Build standalone legend plots (not extracted from a panel; extracted from
## dedicated ggplots that still have their legends)
build_legends <- function(area_res, stack = TRUE) {
  if (!requireNamespace("cowplot", quietly = TRUE)) stop("Package 'cowplot' is required.")
  
  if (is.null(area_res$radius_legend_plot) || is.null(area_res$pure_legend_plot)) {
    stop("area_res must contain $radius_legend_plot and $pure_legend_plot")
  }
  
  leg_radius <- cowplot::get_legend(area_res$radius_legend_plot)
  leg_pure   <- cowplot::get_legend(area_res$pure_legend_plot)
  
  p_radius <- cowplot::plot_grid(leg_radius)
  p_pure   <- cowplot::plot_grid(leg_pure)
  
  if (!isTRUE(stack)) {
    return(list(pure_legend = p_pure, radius_legend = p_radius))
  }
  
  list(
    pure_legend   = p_pure,
    radius_legend = p_radius,
    both_legends  = cowplot::plot_grid(p_pure, p_radius, ncol = 1, rel_heights = c(1, 1))
  )
}

## 1. Area marker analysis
## - returns: panel plots (no legends) + legend-capable plots for extraction
area_marker_analysis <- function(
    seurat_object,
    km_df,
    gene_set,
    k_cluster        = "Cluster 2",
    radius,
    coord_type       = c("pxl", "array"),
    verbose          = TRUE,
    progress_every   = 10,
    title_size_panel = 16
) {
  coord_type <- match.arg(coord_type)
  
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Package 'ggplot2' is required for plotting.")
  
  meta <- as.data.frame(seurat_object@meta.data)
  
  coord_cols <- if (coord_type == "pxl") {
    c("pxl_row_in_fullres", "pxl_col_in_fullres")
  } else {
    c("array_row", "array_col")
  }
  
  if (!all(coord_cols %in% colnames(meta))) {
    stop("Coordinate columns ", paste(coord_cols, collapse = ", "),
         " are not present in seurat_object@meta.data")
  }
  
  coords <- as.matrix(meta[, coord_cols])
  rownames(coords) <- rownames(meta)
  n_spots <- nrow(coords)
  
  km_df$Barcode <- as.character(km_df$Barcode)
  km_df$Cluster <- as.character(km_df$Cluster)
  
  cluster_barcodes <- km_df$Barcode[km_df$Cluster == k_cluster]
  cluster_barcodes <- intersect(cluster_barcodes, rownames(meta))
  if (length(cluster_barcodes) == 0) stop("No barcodes from ", k_cluster, " found in Seurat meta data")
  
  idx_c2 <- match(cluster_barcodes, rownames(coords))
  n_c2   <- length(idx_c2)
  
  if (verbose) {
    cat("[radius] total spots:", n_spots, " target", k_cluster, "spots:", n_c2, "\n")
  }
  
  ## - in-radius classification (fast if RANN exists) -
  in_radius <- rep(FALSE, n_spots)
  names(in_radius) <- rownames(coords)
  
  if (requireNamespace("RANN", quietly = TRUE)) {
    if (verbose) cat("[radius] Using RANN::nn2 for fast nearest neighbour search\n")
    t0 <- Sys.time()
    nn <- RANN::nn2(
      data  = coords[idx_c2, , drop = FALSE],
      query = coords,
      k     = 1
    )
    in_radius <- nn$nn.dists[, 1] < radius
    names(in_radius) <- rownames(coords)
    if (verbose) {
      elapsed <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
      cat("[radius] Finished RANN computation in", round(elapsed, 2), "seconds\n")
    }
  } else {
    if (verbose) cat("[radius] RANN not available, using base R loop\n")
    R2 <- radius * radius
    t0 <- Sys.time()
    
    k <- 1
    while (k <= n_c2) {
      j <- idx_c2[k]
      remaining <- which(!in_radius)
      dx <- coords[remaining, 1] - coords[j, 1]
      dy <- coords[remaining, 2] - coords[j, 2]
      dist2 <- dx * dx + dy * dy
      in_radius[remaining] <- in_radius[remaining] | (dist2 < R2)
      
      if (verbose && (k == 1 || k == n_c2 || (k %% progress_every == 0))) {
        elapsed <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
        rate    <- elapsed / k
        eta     <- (n_c2 - k) * rate
        cat(sprintf("[radius] %d/%d (%.1f%%) done, elapsed %.1fs, ETA %.1fs\n",
                    k, n_c2, 100 * k / n_c2, elapsed, eta))
      }
      k <- k + 1
    }
  }
  
  near_spots <- names(in_radius)[in_radius]
  far_spots  <- names(in_radius)[!in_radius]
  
  ## - markers present in meta.data -
  all_markers <- unique(stats::na.omit(as.vector(gene_set)))
  missing_markers <- setdiff(all_markers, colnames(meta))
  if (length(missing_markers) > 0 && verbose) {
    cat("Warning: markers not found in meta.data and ignored:\n",
        paste(missing_markers, collapse = ", "), "\n")
  }
  all_markers <- intersect(all_markers, colnames(meta))
  if (length(all_markers) == 0) stop("No markers from gene_set are present in meta.data.")
  marker_meta <- meta[, all_markers, drop = FALSE]
  
  ## Radius plot, with a legend and for the panel ####
  plot_df_radius <- data.frame(
    spot      = rownames(meta),
    row_coord = coords[, 1],
    col_coord = coords[, 2],
    in_radius = in_radius
  )
  plot_df_radius$radius_group <- ifelse(plot_df_radius$in_radius, "<R", ">=R")
  plot_df_radius <- plot_df_radius[order(plot_df_radius$in_radius), ]
  
  gg_radius_leg <- ggplot2::ggplot(
    plot_df_radius,
    ggplot2::aes(x = col_coord, y = row_coord, color = radius_group)
  ) +
    ggplot2::geom_point(size = 0.5) +
    ggplot2::theme_void() +
    ggplot2::scale_y_reverse() +
    ggplot2::scale_color_manual(
      name   = "Distance",
      values = c("<R" = "orangered", ">=R" = "grey70"),
      labels = c("Within radius", "Outside radius"),
      guide  = ggplot2::guide_legend(override.aes = list(size = 4.5))
    ) +
    ggplot2::coord_fixed() +
    ggplot2::theme(
      legend.title         = ggplot2::element_text(size = 26, face = "bold"),
      legend.text          = ggplot2::element_text(size = 14),
      legend.position      = c(0.96, 0.12),
      legend.justification = c(1, 0),
      legend.background    = ggplot2::element_rect(
        fill   = ggplot2::alpha("white", 0.8),
        colour = NA
      ),
      legend.box.margin    = ggplot2::margin(0, 0, 0, 0)
    )
  
  ## panel plot: NO legend + title only
  gg_radius_panel <- panelify_plot(
    gg_radius_leg,
    title = "Area",
    title_size = title_size_panel
  )
  
  ## Marker plots of every cluster, and the contingency tables ####
  cluster_tables <- list()
  cluster_plots  <- list()
  
  ## store ONE legend-capable "pure vs other" plot (first valid cluster)
  pure_legend_plot <- NULL
  
  if (verbose) cat("[markers] starting per-cluster marker analysis,", ncol(gene_set), "clusters\n")
  t_clusters0 <- Sys.time()
  
  cl_index <- 1
  while (cl_index <= ncol(gene_set)) {
    cl_name <- colnames(gene_set)[cl_index]
    
    cluster_markers <- gene_set[, cl_name]
    cluster_markers <- unique(stats::na.omit(cluster_markers))
    cluster_markers <- intersect(cluster_markers, all_markers)
    
    if (length(cluster_markers) == 0) {
      if (verbose) cat("[markers]", cl_name, ": no valid markers, skipping\n")
      cl_index <- cl_index + 1
      next
    }
    
    other_markers <- setdiff(all_markers, cluster_markers)
    
    cluster_sum <- rowSums(marker_meta[, cluster_markers, drop = FALSE])
    other_sum <- if (length(other_markers) > 0) {
      rowSums(marker_meta[, other_markers, drop = FALSE])
    } else {
      rep(0, nrow(marker_meta))
    }
    
    ## pure cluster: cluster markers > 0 and all other markers == 0
    pure_cluster <- (cluster_sum > 0) & (other_sum == 0)
    
    ## contingency table
    n11 <- sum(in_radius & pure_cluster)
    n21 <- sum(!in_radius & pure_cluster)
    n12 <- sum(in_radius & !pure_cluster)
    n22 <- sum(!in_radius & !pure_cluster)
    
    tab <- matrix(c(n11, n12, n21, n22), nrow = 2, byrow = TRUE)
    rownames(tab) <- c("in_radius", "out_radius")
    colnames(tab) <- c("pure_cluster", "other_spots")
    cluster_tables[[cl_name]] <- tab
    
    ## plotting data
    plot_df_cluster <- data.frame(
      spot         = rownames(meta),
      row_coord    = coords[, 1],
      col_coord    = coords[, 2],
      pure_cluster = pure_cluster
    )
    plot_df_cluster$marker_group <- ifelse(plot_df_cluster$pure_cluster, "pure_cluster", "other")
    plot_df_cluster <- plot_df_cluster[order(plot_df_cluster$pure_cluster), ]
    
    gg_cl_leg <- ggplot2::ggplot(
      plot_df_cluster,
      ggplot2::aes(x = col_coord, y = row_coord, color = marker_group)
    ) +
      ggplot2::geom_point(size = 0.5) +
      ggplot2::theme_void() +
      ggplot2::scale_y_reverse() +
      ggplot2::scale_color_manual(
        name   = "Pure spots",
        values = c("pure_cluster" = "dodgerblue1", "other" = "grey70"),
        labels = c("Pure cluster", "Other spots"),
        guide  = ggplot2::guide_legend(override.aes = list(size = 4.5))
      ) +
      ggplot2::coord_fixed() +
      ggplot2::theme(
        legend.title         = ggplot2::element_text(size = 26, face = "bold"),
        legend.text          = ggplot2::element_text(size = 14),
        legend.position      = c(0.96, 0.12),
        legend.justification = c(1, 0),
        legend.background    = ggplot2::element_rect(
          fill   = ggplot2::alpha("white", 0.8),
          colour = NA
        ),
        legend.box.margin    = ggplot2::margin(0, 0, 0, 0)
      )
    
    ## capture a single legend plot (first valid one)
    if (is.null(pure_legend_plot)) pure_legend_plot <- gg_cl_leg
    
    ## panel version
    gg_cl_panel <- panelify_plot(
      gg_cl_leg,
      title = cl_name,
      title_size = title_size_panel
    )
    
    cluster_plots[[cl_name]] <- gg_cl_panel
    
    if (verbose) {
      elapsed_cl <- as.numeric(difftime(Sys.time(), t_clusters0, units = "secs"))
      cat(sprintf("[markers] %d/%d clusters done (%s), elapsed %.1fs\n",
                  cl_index, ncol(gene_set), cl_name, elapsed_cl))
    }
    
    cl_index <- cl_index + 1
  }
  
  if (is.null(pure_legend_plot)) {
    stop("Could not build any cluster plot with valid markers, so no Pure/Other legend is available.")
  }
  
  list(
    near_spots               = near_spots,
    far_spots                = far_spots,
    in_radius_logical        = in_radius,
    
    ## panel-ready plots (no legends)
    radius_plot              = gg_radius_panel,
    marker_plots_per_cluster = cluster_plots,
    
    ## tables
    tables_per_cluster       = cluster_tables,
    
    ## legend-capable plots to build standalone legends
    radius_legend_plot       = gg_radius_leg,
    pure_legend_plot         = pure_legend_plot
  )
}

## RR for one cluster, optional bootstrap, fixed blocks ####
compute_spatial_rr_block <- function(
    seurat_object,
    area_res,
    gene_set,
    cluster_name,
    coord_type    = c("pxl", "array"),
    B             = 500,
    n_row_blocks  = 10,
    n_col_blocks  = 10,
    seed          = NULL,
    do_bootstrap  = TRUE
) {
  coord_type <- match.arg(coord_type)
  if (!is.null(seed)) set.seed(seed)
  
  meta <- as.data.frame(seurat_object@meta.data)
  
  coord_cols <- if (coord_type == "pxl") {
    c("pxl_row_in_fullres", "pxl_col_in_fullres")
  } else {
    c("array_row", "array_col")
  }
  if (!all(coord_cols %in% colnames(meta))) {
    stop("Coordinate columns ", paste(coord_cols, collapse = ", "), " not found in meta.data")
  }
  
  coords <- as.matrix(meta[, coord_cols])
  rownames(coords) <- rownames(meta)
  
  in_radius <- area_res$in_radius_logical[rownames(meta)]
  if (any(is.na(in_radius))) stop("Names of area_res$in_radius_logical do not match rownames(meta)")
  
  if (!(cluster_name %in% colnames(gene_set))) {
    warning("cluster_name ", cluster_name, " not found in colnames(gene_set); returning NA.")
    return(data.frame(cluster=cluster_name, RR=NA_real_, logRR=NA_real_, lower_CI=NA_real_, upper_CI=NA_real_, p_value=NA_real_, B_effective=0L))
  }
  
  all_markers <- stats::na.omit(as.vector(gene_set))
  all_markers <- all_markers[all_markers %in% colnames(meta)]
  if (length(all_markers) == 0) {
    warning("No markers from gene_set are present in meta.data for cluster ", cluster_name)
    return(data.frame(cluster=cluster_name, RR=NA_real_, logRR=NA_real_, lower_CI=NA_real_, upper_CI=NA_real_, p_value=NA_real_, B_effective=0L))
  }
  
  cluster_markers <- gene_set[, cluster_name]
  cluster_markers <- stats::na.omit(cluster_markers)
  cluster_markers <- cluster_markers[cluster_markers %in% all_markers]
  if (length(cluster_markers) == 0) {
    warning("No valid markers for cluster ", cluster_name, " in meta.data; returning NA.")
    return(data.frame(cluster=cluster_name, RR=NA_real_, logRR=NA_real_, lower_CI=NA_real_, upper_CI=NA_real_, p_value=NA_real_, B_effective=0L))
  }
  
  other_markers <- all_markers[!(all_markers %in% cluster_markers)]
  
  marker_meta <- meta[, all_markers, drop = FALSE]
  cluster_sum <- rowSums(marker_meta[, cluster_markers, drop = FALSE])
  other_sum <- if (length(other_markers) > 0) rowSums(marker_meta[, other_markers, drop = FALSE]) else rep(0, nrow(marker_meta))
  
  pure_cluster <- (cluster_sum > 0) & (other_sum == 0)
  
  compute_rr <- function(inR, pure) {
    a <- sum(inR & pure)
    b <- sum(inR & !pure)
    c <- sum(!inR & pure)
    d <- sum(!inR & !pure)
    total_in  <- a + b
    total_out <- c + d
    if (total_in == 0 || total_out == 0) return(NA_real_)
    risk_in  <- a / total_in
    risk_out <- c / total_out
    if (risk_out == 0) return(NA_real_)
    risk_in / risk_out
  }
  
  RR_obs <- compute_rr(in_radius, pure_cluster)
  if (is.na(RR_obs) || RR_obs <= 0) {
    warning("RR cannot be computed for cluster ", cluster_name, " (no pure spots or degenerate table).")
    return(data.frame(cluster=cluster_name, RR=NA_real_, logRR=NA_real_, lower_CI=NA_real_, upper_CI=NA_real_, p_value=NA_real_, B_effective=0L))
  }
  logRR_obs <- log(RR_obs)
  
  if (!isTRUE(do_bootstrap) || B <= 0) {
    return(data.frame(cluster=cluster_name, RR=RR_obs, logRR=logRR_obs, lower_CI=NA_real_, upper_CI=NA_real_, p_value=NA_real_, B_effective=0L))
  }
  
  row_bin  <- cut(coords[, 1], breaks = n_row_blocks, labels = FALSE)
  col_bin  <- cut(coords[, 2], breaks = n_col_blocks, labels = FALSE)
  block_id <- paste(row_bin, col_bin, sep = "_")
  
  block_levels  <- block_id[!duplicated(block_id)]
  n_blocks      <- length(block_levels)
  block_indices <- vector("list", length = n_blocks)
  for (i_block in seq_len(n_blocks)) {
    blk_label <- block_levels[i_block]
    block_indices[[i_block]] <- which(block_id == blk_label)
  }
  
  logRR_boot <- rep(NA_real_, B)
  for (b in seq_len(B)) {
    sampled_blocks <- sample.int(n_blocks, size = n_blocks, replace = TRUE)
    idx_b <- unlist(block_indices[sampled_blocks], use.names = FALSE)
    RR_b <- compute_rr(in_radius[idx_b], pure_cluster[idx_b])
    if (!is.na(RR_b) && RR_b > 0) logRR_boot[b] <- log(RR_b)
  }
  
  logRR_boot <- logRR_boot[is.finite(logRR_boot)]
  B_eff <- length(logRR_boot)
  
  if (B_eff < 2L) {
    warning("Very few valid bootstrap replicates for cluster ", cluster_name)
    return(data.frame(cluster=cluster_name, RR=RR_obs, logRR=logRR_obs, lower_CI=NA_real_, upper_CI=NA_real_, p_value=NA_real_, B_effective=B_eff))
  }
  
  se_logRR <- stats::sd(logRR_boot)
  if (se_logRR <= 0) {
    warning("Zero bootstrap variance for cluster ", cluster_name)
    return(data.frame(cluster=cluster_name, RR=RR_obs, logRR=logRR_obs, lower_CI=NA_real_, upper_CI=NA_real_, p_value=NA_real_, B_effective=B_eff))
  }
  
  z <- 1.96
  lower <- exp(logRR_obs - z * se_logRR)
  upper <- exp(logRR_obs + z * se_logRR)
  z_stat <- logRR_obs / se_logRR
  p_val <- 2 * stats::pnorm(-abs(z_stat))
  
  data.frame(cluster=cluster_name, RR=RR_obs, logRR=logRR_obs, lower_CI=lower, upper_CI=upper, p_value=p_val, B_effective=B_eff)
}

## RR for all clusters ####
compute_spatial_rr_all_clusters <- function(
    seurat_object,
    area_res,
    gene_set,
    coord_type    = "pxl",
    B             = 500,
    n_row_blocks  = 10,
    n_col_blocks  = 10,
    seed_base     = 1,
    do_bootstrap  = TRUE
) {
  cl_names <- names(area_res$tables_per_cluster)
  out_list <- vector("list", length(cl_names))
  for (i in seq_along(cl_names)) {
    cl_name <- cl_names[i]
    out_list[[i]] <- compute_spatial_rr_block(
      seurat_object = seurat_object,
      area_res      = area_res,
      gene_set      = gene_set,
      cluster_name  = cl_name,
      coord_type    = coord_type,
      B             = B,
      n_row_blocks  = n_row_blocks,
      n_col_blocks  = n_col_blocks,
      seed          = seed_base + i,
      do_bootstrap  = do_bootstrap
    )
  }
  rr_tab <- do.call(rbind, out_list)
  rownames(rr_tab) <- NULL
  rr_tab
}

## Multi sample wrapper ####
run_area_rr_multi_samples <- function(
    base_data_dir,
    kmeans_dir,
    gene_set,
    radius,
    coord_type       = "pxl",
    B_boot           = 500,
    n_row_blocks     = 10,
    n_col_blocks     = 10,
    verbose          = TRUE,
    sample_k_cluster = NULL,
    do_bootstrap     = TRUE,
    title_size_panel = 16
) {
  if (!requireNamespace("Seurat", quietly = TRUE)) stop("Seurat package is required.")
  if (!requireNamespace("cowplot", quietly = TRUE)) stop("cowplot package is required.")
  if (!requireNamespace("arrow", quietly = TRUE)) stop("arrow package is required for read_parquet.")
  if (!requireNamespace("readr", quietly = TRUE)) stop("readr package is required for read_csv.")
  
  folders <- list.files(base_data_dir)
  folders <- folders[nchar(folders) == 4]
  
  if (verbose) cat("Samples found:", paste(folders, collapse = ", "), "\n")
  
  if (is.null(sample_k_cluster)) {
    sample_k_cluster <- setNames(rep("Cluster 2", length(folders)), folders)
    if ("NAT3" %in% folders) sample_k_cluster["NAT3"] <- "Cluster 3"
  }
  
  per_sample_results <- list()
  rr_all_samples     <- list()
  
  for (s in seq_along(folders)) {
    sample_id <- folders[s]
    if (verbose) cat("\n=== Sample:", sample_id, "===\n")
    
    k_cluster <- sample_k_cluster[[sample_id]]
    if (is.null(k_cluster)) k_cluster <- "Cluster 2"
    if (verbose) cat("Using K-means cluster:", k_cluster, "as target area\n")
    
    sample_dir <- file.path(base_data_dir, sample_id, "8um")
    counts_dir <- file.path(sample_dir, "filtered_feature_bc_matrix")
    pos_file   <- file.path(sample_dir, "spatial", "tissue_positions.parquet")
    
    counts_matrix <- Seurat::Read10X(counts_dir)
    poaraq        <- arrow::read_parquet(pos_file)
    
    seurat_object <- CreateImageData(
      counts_matrix = counts_matrix,
      poaraq        = poaraq,
      markers       = c(gene_set)
    )
    
    km_file <- file.path(kmeans_dir, paste0("KM2", sample_id, ".csv"))
    km_df   <- as.data.frame(readr::read_csv(km_file, show_col_types = FALSE))
    names(km_df)[2] <- "Cluster"
    
    area_res <- area_marker_analysis(
      seurat_object    = seurat_object,
      km_df            = km_df,
      gene_set         = gene_set,
      k_cluster        = k_cluster,
      radius           = radius,
      coord_type       = coord_type,
      verbose          = verbose,
      title_size_panel = title_size_panel
    )
    
    ## 4x4 combined plot: first area, then all clusters (ALL legend-free)
    all_plots <- c(list(area_res$radius_plot), area_res$marker_plots_per_cluster)
    
    combined_plot <- cowplot::plot_grid(
      plotlist = all_plots,
      ncol     = 4
    )
    
    ## RR table
    rr_tab <- compute_spatial_rr_all_clusters(
      seurat_object = seurat_object,
      area_res      = area_res,
      gene_set      = gene_set,
      coord_type    = coord_type,
      B             = if (do_bootstrap) B_boot else 0,
      n_row_blocks  = n_row_blocks,
      n_col_blocks  = n_col_blocks,
      seed_base     = 10 * s,
      do_bootstrap  = do_bootstrap
    )
    rr_tab$sample <- sample_id
    
    ## Standalone legend plots for this sample (works even though combined_plot has no legends)
    legends <- build_legends(area_res)
    
    per_sample_results[[sample_id]] <- list(
      area_res      = area_res,
      combined_plot = combined_plot,
      rr_table      = rr_tab,
      legends       = legends
    )
    
    rr_all_samples[[sample_id]] <- rr_tab[, c("cluster", "RR", "logRR", "sample")]
  }
  
  rr_all <- do.call(rbind, rr_all_samples)
  rownames(rr_all) <- NULL
  
  list(per_sample = per_sample_results, rr_all = rr_all)
}

# Run ####
base_data_dir <- visium_dir
kmeans_dir    <- file.path(data_dir, "Kmeans2Files")
gene_set      <- colon_gene_set

res_multi <- run_area_rr_multi_samples(
  base_data_dir = base_data_dir,
  kmeans_dir    = kmeans_dir,
  gene_set      = gene_set,
  radius        = 200,
  coord_type    = "pxl",
  B_boot        = 0,          # no bootstrap
  n_row_blocks  = 10,
  n_col_blocks  = 10,
  verbose       = TRUE,title_size_panel = 60
)

res_multi$rr_all$NormalTumor <- substr(res_multi$rr_all$sample,1,3) 
res_multi$rr_all$NormalTumor <- ordered(res_multi$rr_all$NormalTumor,c("NAT","CRC"))
res_multi$rr_all$cluster <- ordered(res_multi$rr_all$cluster ,c("CAF","Adamdec1 Fibro","General Fibro","Sox6 Fibro","Pericyte","Endothelial","Monocyte/Granulocyte","T-cell","B cell","Plasma","Epithelial"))
write.csv(res_multi$rr_all, file.path(figures_dir, "AreaAnalysisAllRROutputs.csv"), row.names = FALSE)
ggsave(file.path(figures_dir, "SupFigure5_RRplot.pdf"), plot = plot_rr_horizontal(res_multi$rr_all), width = 11, height = 14, units = "in", dpi = 300)
ggsave(file.path(figures_dir, "SupFigure5_NAT5.pdf"), plot = res_multi$per_sample$NAT5$combined_plot, width = 35, height = 20, units = "in", dpi = 300)
ggsave(file.path(figures_dir, "SupFigure5_CRC5.pdf"), plot = res_multi$per_sample$CRC5$combined_plot, width = 35, height = 20, units = "in", dpi = 300)

ggsave(file.path(figures_dir, "SupFigure5_NAT5.png"), plot = res_multi$per_sample$NAT5$combined_plot, width = 35, height = 20, units = "in", dpi = 300)
ggsave(file.path(figures_dir, "SupFigure5_CRC5.png"), plot = res_multi$per_sample$CRC5$combined_plot, width = 35, height = 20, units = "in", dpi = 300)
