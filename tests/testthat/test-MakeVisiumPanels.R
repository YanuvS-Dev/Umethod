# Made up section of 20 x 20 spots, 30 pixels apart
positions <- expand.grid(array_row = 0:19, array_col = 0:19)
positions$barcode <- paste0("spot", 1:400)
positions$pxl_row_in_fullres <- 30 * positions$array_row
positions$pxl_col_in_fullres <- 30 * positions$array_col

# GeneA on the left side, GeneB at the bottom
counts <- rbind(GeneA = pmax(0, 10 - positions$array_col), GeneB = pmax(0, positions$array_row - 9))
colnames(counts) <- positions$barcode

image_data <- suppressWarnings(
  CreateImageData(Matrix::Matrix(counts, sparse = TRUE), positions, markers = c("GeneA", "GeneB"))
)
signature_map <- UmethodSignatureMap(image_data, cbind(Left = "GeneA", Bottom = "GeneB"), statistics = FALSE)

test_that("there is one panel per signature", {
  skip_if_not_installed("ggplot2")
  res <- MakeVisiumPanels(signature_map, labels = c("Left", "Bottom"))

  expect_length(res$plots, 2)
  expect_equal(res$plots[[2]]$labels$title, "Bottom")
  expect_equal(nrow(ggplot2::layer_data(res$plots[[1]], 1)), 200)
})

test_that("um_per_px sets the length of the scale bar", {
  skip_if_not_installed("ggplot2")
  res <- MakeVisiumPanels(signature_map, scalebar_um = 80, um_per_px = 8 / 30)

  expect_equal(res$scalebar_px, 300)
})

test_that("a global max gives the same transparency scale to all samples", {
  skip_if_not_installed("ggplot2")
  global_max <- list(Signature.Left = 20, Signature.Bottom = 20)
  res <- MakeVisiumPanels(signature_map, use_global_max = TRUE, global_max = global_max)

  # The highest value is 10 of 20, the transparency range is 0.1 to 1
  expect_equal(max(ggplot2::layer_data(res$plots[[1]], 1)$alpha), 0.55)
})
