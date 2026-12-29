# Made up section of 20 x 20 spots, 30 pixels apart
positions <- expand.grid(array_row = 0:19, array_col = 0:19)
positions$barcode <- paste0("spot", 1:400)
positions$pxl_row_in_fullres <- 30 * positions$array_row
positions$pxl_col_in_fullres <- 30 * positions$array_col

# GeneA and GeneB on the left side, GeneC at the bottom
counts <- rbind(
  GeneA = pmax(0, 10 - positions$array_col),
  GeneB = 3 * pmax(0, 10 - positions$array_col),
  GeneC = pmax(0, positions$array_row - 9)
)
colnames(counts) <- positions$barcode

image_data <- suppressWarnings(
  CreateImageData(Matrix::Matrix(counts, sparse = TRUE), positions, markers = c("GeneA", "GeneB", "GeneC"))
)
gene_set <- cbind(Left = c("GeneA", "GeneB"), Bottom = c("GeneC", NA))

test_that("a signature is the mean count of its genes", {
  res <- UmethodSignatureMap(image_data, gene_set, statistics = FALSE)
  left <- res$signatureLong[res$signatureLong$Class == "Signature.Left", ]

  expect_equal(max(left$value, na.rm = TRUE), 20)
  expect_equal(sum(!is.na(left$value)), 200)
})

test_that("every spot gets its highest signature", {
  res <- UmethodSignatureMap(image_data, gene_set, statistics = FALSE)
  spot <- res$highest_score_data[res$highest_score_data$pxl_col_in_fullres == 0 & res$highest_score_data$pxl_row_in_fullres == 30 * 19, ]

  # Left 20, Bottom 10
  expect_equal(as.character(spot$Class), "Signature.Left")
  expect_equal(nrow(res$highest_score_data), 300)
})

test_that("only the progress is printed", {
  printed <- capture.output(res <- UmethodSignatureMap(image_data, gene_set))

  expect_equal(printed, paste("Finished average expression calculation of", c("Left ", "Bottom ")))
  expect_silent(UmethodSignatureMap(image_data, gene_set, statistics = FALSE))
})

test_that("one signature works", {
  res <- UmethodSignatureMap(image_data, gene_set[, "Left", drop = FALSE], statistics = FALSE)

  expect_equal(res$Classlist, "Signature.Left")
  expect_equal(nrow(res$highest_score_data), 200)
})
