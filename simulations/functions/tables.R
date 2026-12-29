# Selection rules, ranked lists, AUROC and tables ####
# Functions only

## Rules ####
# Every rule is applied to the genes of one cluster. The default filters of Seurat::FindAllMarkers()
# are: at least 1% of the cells of one of the two groups, log2 fold change above 0.1, p-value below 0.01

rules <- list(
  "U > 0.2" = function(x) x$Uscore > 0.2,
  "U > 0.2 and PairMax" = function(x) x$Uscore > 0.2 & x$PairMax_p_BH < 0.05,
  "U > 0.2 and z-score test" = function(x) x$Uscore > 0.2 & x$z_p_BH < 0.05,
  "PairMax" = function(x) x$PairMax_p_BH < 0.05,
  "Wilcoxon workflow" = function(x) x$Wilcoxon_p_Bonferroni < 0.05 & x$log2FC > 2,
  "Wilcoxon, BH" = function(x) x$Wilcoxon_p_BH < 0.05
)
PassWorkflow <- rules[["Wilcoxon workflow"]]
PassSeuratDefault <- function(x) pmax(x$pct.1, x$pct.2) >= 0.01 & x$log2FC > 0.1 & 2 * x$Wilcoxon_p < 0.01

## The first n genes of a ranking ####
# pass: only these genes are ranked

TopGenes <- function(score, n, pass = TRUE) {
  score[!(pass %in% TRUE) | !is.finite(score)] <- NA
  seq_along(score) %in% head(order(-score, na.last = NA), n)
}

## Mean over the clusters ####
# x has one row for every cluster and method. FDR: the share of the selected genes that are not true
# UEGs, 0 if nothing was selected. by: the columns that define the groups

MeanOverClusters <- function(x, by) {
  x$False_genes <- x$Selected - x$True_UEGs
  x$FDR <- x$False_genes / pmax(x$Selected, 1)
  x$Power <- ifelse(x$UEGs > 0, x$True_UEGs / x$UEGs, NA)
  groups <- interaction(x[by], drop = TRUE, lex.order = TRUE)
  out <- unique(x[by])
  i <- match(interaction(out, drop = TRUE, lex.order = TRUE), levels(groups))
  Mean <- function(column) as.vector(tapply(column, groups, mean, na.rm = TRUE))[i]
  out$Clusters <- as.vector(table(groups))[i]
  out$Selected <- Mean(x$Selected)
  out$True_UEGs <- Mean(x$True_UEGs)
  out$False_genes <- Mean(x$False_genes)
  out$FDR_pct <- 100 * Mean(x$FDR)
  out$Power_pct <- 100 * Mean(x$Power)
  out$Clusters_with_a_gene_pct <- 100 * Mean(x$Selected > 0)
  out
}

## AUROC ####
# Probability that a true UEG has a higher score than another gene

AUROC <- function(score, UEG) {
  use <- is.finite(score)
  score <- rank(score[use])
  UEG <- UEG[use]
  n <- sum(UEG)
  if (n == 0) return(NA)
  (sum(score[UEG]) - n * (n + 1) / 2) / (n * sum(!UEG))
}

# A low p-value is a high score. Genes with the same p-value are sorted by a second score
ScoreFromP <- function(p, second) {
  score <- numeric(length(p))
  score[order(p, -second)] <- rev(seq_along(p))
  score
}

## Write a table into results/, numbers with three decimals ####

WriteTable <- function(x, file) {
  dir.create(results_dir, showWarnings = FALSE)
  options(scipen = 100)
  x[] <- lapply(x, function(i) if (is.numeric(i)) round(i, 3) else i)
  write.csv(x, file.path(results_dir, file), row.names = FALSE, na = "")
}
