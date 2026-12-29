#' U-Method: MakeVisiumPanels Function
#'
#' Plots one spatial map per signature from the UmethodSignatureMap output, with a scale bar.
#'
#' @param datainput_control The output list of \link{UmethodSignatureMap}.
#' @param capture_um Width of the capture area in micrometers. Default is 6500 (Visium HD).
#' @param scalebar_um Length of the scale bar in micrometers. Default is 350.
#' @param point_size Point size for all panels. Default is 0.1.
#' @param point_sizes Optional named vector with a point size for specific panels, e.g. c("1" = 0.02) for the first panel.
#' @param labels Optional vector of panel titles, in the order of `Classlist`. If NULL, no titles are added.
#' @param scalebar_lwd Line width of the scale bar. Default is 1.5.
#' @param use_global_max Logical; if TRUE, transparency is scaled by `global_max`, so panels of different samples can be compared. Default is FALSE.
#' @param global_max A named list with the maximum value of each signature, used when `use_global_max` is TRUE.
#' @param um_per_px Optional micrometers per pixel of the image. If NULL, the spots are assumed to cover the full capture area.
#'
#' @return A list with:
#'   - plots: a list of ggplots, one per signature
#'   - scalebar_um: scale bar length in micrometers
#'   - scalebar_px: scale bar length in pixels
#'   - xlim: x range of the spots in pixels
#'   - ylim: y range of the spots in pixels
#' @export
MakeVisiumPanels <- function(datainput_control,
                             capture_um = 6500,
                             scalebar_um = 350,
                             point_size = 0.1,
                             point_sizes = NULL,
                             labels = NULL,
                             scalebar_lwd = 1.5,
                             use_global_max = FALSE,
                             global_max = NULL,
                             um_per_px = NULL) {

  xlim_all <- range(datainput_control$signatureLong$pxl_col_in_fullres, na.rm = TRUE)
  ylim_all <- range(datainput_control$signatureLong$pxl_row_in_fullres, na.rm = TRUE)

  x_range_px <- diff(xlim_all)
  if (is.null(um_per_px)) {
    um_per_px <- capture_um / x_range_px
  }
  bar_px <- scalebar_um / um_per_px

  inset_x <- 0.02 * x_range_px
  inset_y <- 0.02 * diff(ylim_all)
  y_bar <- ylim_all[2] - inset_y

  # Same transparency scale in all panels when a global max is used
  if (isTRUE(use_global_max)) {
    alpha_limits <- c(0, 1)
  } else {
    alpha_limits <- NULL
  }

  g <- vector("list", length(datainput_control$Classlist))

  for (i in datainput_control$Classlist) {

    idx <- which(datainput_control$Classlist == i)

    df_i <- datainput_control$signatureLong[
      datainput_control$signatureLong$Class == i & !is.na(datainput_control$signatureLong$value),
      , drop = FALSE
    ]

    if (nrow(df_i) > 0) {
      if (isTRUE(use_global_max)) {
        if (is.null(global_max) || is.null(global_max[[i]])) {
          stop("use_global_max=TRUE but global_max is missing or does not contain an entry for class: ", i)
        }
        denom <- as.numeric(global_max[[i]])
      } else {
        denom <- max(df_i$value, na.rm = TRUE)
      }
      if (!is.finite(denom) || denom <= 0) denom <- max(df_i$value, na.rm = TRUE)
      df_i$alpha_plot <- pmin(df_i$value / denom, 1)
    } else {
      df_i$alpha_plot <- numeric(0)
    }

    ps <- point_size
    if (!is.null(point_sizes) && as.character(idx) %in% names(point_sizes)) {
      ps <- point_sizes[[as.character(idx)]]
    }

    g[[idx]] <- ggplot2::ggplot(df_i, ggplot2::aes(x = pxl_col_in_fullres, y = pxl_row_in_fullres)) +
      ggplot2::geom_point(
        ggplot2::aes(alpha = alpha_plot),
        color = datainput_control$signature_colors[idx],
        size = ps
      ) +
      ggplot2::annotate(
        "segment",
        x = xlim_all[2] - inset_x - bar_px,
        xend = xlim_all[2] - inset_x,
        y = y_bar,
        yend = y_bar,
        linewidth = scalebar_lwd,
        color = "black"
      ) +
      ggplot2::labs(title = if (!is.null(labels)) labels[idx] else NULL) +
      ggplot2::scale_alpha(guide = "none", limits = alpha_limits) +
      ggplot2::scale_y_reverse(limits = c(ylim_all[2], ylim_all[1]), expand = c(0, 0)) +
      ggplot2::scale_x_continuous(limits = xlim_all, expand = c(0, 0)) +
      ggplot2::coord_fixed() +
      ggplot2::theme_void() +
      ggplot2::theme(
        plot.background  = ggplot2::element_rect(fill = "white", color = NA),
        panel.background = ggplot2::element_rect(fill = "white", color = NA),
        plot.margin      = ggplot2::margin(2, 0, 0, 0),
        plot.title       = ggplot2::element_text(hjust = 0.5, size = 10, margin = ggplot2::margin(b = 2)),
        legend.position  = "none"
      )
  }

  list(plots = g, scalebar_um = scalebar_um, scalebar_px = bar_px, xlim = xlim_all, ylim = ylim_all)
}

# Column names used inside aes()
utils::globalVariables(c("pxl_col_in_fullres", "pxl_row_in_fullres", "alpha_plot"))
