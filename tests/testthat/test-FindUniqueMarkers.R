# 10 T cells, 10 B cells and 10 myeloid cells
# CD3D in 9 of 10 T cells, CD79A in 8 B cells and 1 T cell, LYZ in 10 myeloid, 2 T and 3 B cells
counts <- rbind(
  ACTB = rep(5, 30),
  CD3D = rep(c(3, 0), c(9, 21)),
  CD79A = rep(c(1, 0, 2, 0), c(1, 9, 8, 12)),
  LYZ = rep(c(1, 0, 1, 0, 4), c(2, 8, 3, 7, 10)),
  EMPTY = rep(0, 30)
)
colnames(counts) <- paste0("cell", 1:30)

obj <- suppressWarnings(Seurat::CreateSeuratObject(Matrix::Matrix(counts, sparse = TRUE)))
obj$Celltype <- factor(rep(c("T", "B", "Myeloid"), each = 10), levels = c("T", "B", "Myeloid"))

test_that("the U-score is P_in minus the highest P_in of the other clusters", {
  res <- FindUniqueMarkers(obj, group_by = "Celltype", p.threshold = 2)$gene_list_long
  top <- res[!duplicated(res$Cluster), ]

  expect_equal(top$Gene, c("CD3D", "CD79A", "LYZ"))
  expect_equal(top$Uscore, c(0.9, 0.7, 0.7))
  expect_equal(top$P_in, c(0.9, 0.8, 1))
  expect_equal(top$P_out, c(0, 0.1, 0.3))
})

test_that("varfeatures can be in any order", {
  res <- FindUniqueMarkers(obj, group_by = "Celltype", varfeatures = c("LYZ", "CD79A", "CD3D", "not a gene"))

  expect_equal(unname(res$gene_set[1, ]), c("CD3D", "CD79A", "LYZ"))
})

test_that("PairMax is the highest p-value of the proportion tests", {
  res <- FindUniqueMarkers(obj, group_by = "Celltype", p.threshold = 2, test = "PairMax")$gene_list_long

  # LYZ in myeloid cells, the closest cluster is B
  p <- suppressWarnings(prop.test(c(10, 3), c(10, 10), alternative = "greater", correct = FALSE)$p.value)
  expect_equal(res$p.value[res$Gene == "LYZ" & res$Cluster == "Myeloid"], p)

  # Without the B cells, the closest cluster is T
  res <- FindUniqueMarkers(obj, group_by = "Celltype", p.threshold = 2, test = "PairMax", omitCluster = "B")$gene_list_long
  p <- suppressWarnings(prop.test(c(10, 2), c(10, 10), alternative = "greater", correct = FALSE)$p.value)
  expect_equal(res$p.value[res$Gene == "LYZ" & res$Cluster == "Myeloid"], p)

  # Same detection in all clusters
  expect_equal(res$p.value[res$Gene == "ACTB"], c(1, 1))
})

test_that("the test does not change the scores", {
  a <- FindUniqueMarkers(obj, group_by = "Celltype", p.threshold = 2)$gene_list_long
  b <- FindUniqueMarkers(obj, group_by = "Celltype", p.threshold = 2, test = "PairMax")$gene_list_long

  expect_identical(a[, 1:5], b[, 1:5])
  expect_error(FindUniqueMarkers(obj, group_by = "Celltype", test = "t.test"), "z-score")
})
