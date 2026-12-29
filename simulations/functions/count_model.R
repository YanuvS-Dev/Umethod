# Count model ####
# Functions only. A gene is detected in a cell with a known probability. If it is detected, its
# count is 1 + a negative binomial number. So the detection probability and the expression
# magnitude (the counts of the cells that express the gene) can be changed one at a time.

## Detection probabilities of real genes ####
# The share of expressing cells of every gene in the Peng dataset (01_parameters_from_real_cells.R)

RealDetection <- function() {
  read.csv(file.path(parameters_dir, "peng_detection_probabilities.csv"))$Detection
}

## Counts ####
# p and mu: detection probability and mean of the negative binomial number, genes in rows and
# clusters in columns. Every cell has a size factor, the dispersion (size) is 2.

DrawCounts <- function(p, mu, cluster_sizes, seed) {
  set.seed(seed + 2)
  labels <- rep(colnames(p), times = cluster_sizes)
  size_factor <- rlnorm(length(labels), 0, 0.3)
  counts <- matrix(0L, nrow = nrow(p), ncol = length(labels),
                   dimnames = list(rownames(p), paste0("Cell", seq_along(labels))))

  for (cluster in colnames(p)) {
    cells <- which(labels == cluster)
    n <- nrow(p) * length(cells)
    detected <- matrix(rbinom(n, 1, p[, cluster]), nrow = nrow(p))
    mean_counts <- outer(mu[, cluster], size_factor[cells])
    counts[, cells] <- detected * (1L + matrix(rnbinom(n, mu = mean_counts, size = 2), nrow = nrow(p)))
  }
  list(counts = Matrix::Matrix(counts, sparse = TRUE), labels = labels)
}

## True U-score, from the probabilities and not from the counts ####

TrueUscore <- function(p) {
  true_u <- p
  for (k in seq_len(ncol(p))) true_u[, k] <- p[, k] - apply(p[, -k, drop = FALSE], 1, max)
  true_u
}

## Genes that differ between the clusters ####
# The DEGs that are not UEGs are of three kinds, a third of each:
#   magnitude   the same detection probability, 3 to 5 times higher counts
#   small       detection probability higher by 0.03 to 0.12, 1.2 to 2 times higher counts
#   shared      detection probability higher by 0.3 to 0.6 in two clusters

ChooseGenes <- function(n_genes, n_clusters, n_ueg, n_deg, seed) {
  set.seed(seed + 51)
  others <- n_deg - n_ueg
  n <- c(UEG = n_ueg, magnitude = round(others / 3), small = round(others / 3), shared = round(others / 6))
  n["magnitude"] <- n["magnitude"] + others - (n["magnitude"] + n["small"] + 2 * n["shared"])

  genes <- data.frame(Gene = paste0("Gene", seq_len(n_genes)), Kind = "none", Cluster = NA_character_, Cluster2 = NA_character_)
  free <- seq_len(n_genes)
  for (k in seq_len(n_clusters)) {
    for (kind in names(n)) {
      if (n[[kind]] == 0) next
      chosen <- sample(free, n[[kind]])
      free <- setdiff(free, chosen)
      genes$Kind[chosen] <- kind
      genes$Cluster[chosen] <- paste0("Cluster", k)
      if (kind == "shared") genes$Cluster2[chosen] <- paste0("Cluster", k %% n_clusters + 1)
    }
  }
  genes
}

## One dataset ####
# A UEG gets a detection probability that is higher by 0.2 to 0.7 in its cluster (0.95 at most), and
# 1.5 to 3 times higher counts.

SimulateCountModel <- function(n_ueg, n_deg, cluster_sizes, seed, real_detection, n_genes = 6000) {
  clusters <- paste0("Cluster", seq_along(cluster_sizes))
  genes <- ChooseGenes(n_genes, length(clusters), n_ueg, n_deg, seed)
  different <- which(genes$Kind != "none")
  same <- which(genes$Kind == "none")

  # Genes that differ start from a detection probability of 0.02 to 0.75
  set.seed(seed + 101)
  base_p <- numeric(n_genes)
  if (length(different) > 0) base_p[different] <- sample(real_detection[real_detection >= 0.02 & real_detection <= 0.75], length(different), replace = TRUE)
  base_p[same] <- sample(real_detection, length(same), replace = TRUE)
  base_mu <- rlnorm(n_genes, 0.5, 0.8)

  p <- matrix(base_p, n_genes, length(clusters), dimnames = list(genes$Gene, clusters))
  mu <- matrix(base_mu, n_genes, length(clusters), dimnames = list(genes$Gene, clusters))
  for (i in different) {
    cluster <- genes$Cluster[i]
    if (genes$Kind[i] == "UEG") {
      p[i, cluster] <- min(base_p[i] + runif(1, 0.2, 0.7), 0.95)
      mu[i, cluster] <- base_mu[i] * runif(1, 1.5, 3)
    } else if (genes$Kind[i] == "magnitude") {
      mu[i, cluster] <- base_mu[i] * runif(1, 3, 5)
    } else if (genes$Kind[i] == "small") {
      p[i, cluster] <- min(base_p[i] + runif(1, 0.03, 0.12), 0.95)
      mu[i, cluster] <- base_mu[i] * runif(1, 1.2, 2)
    } else {
      p[i, c(cluster, genes$Cluster2[i])] <- min(base_p[i] + runif(1, 0.3, 0.6), 0.95)
    }
  }
  sim <- DrawCounts(p, mu, cluster_sizes, seed)

  # The truth, one row for every gene in every cluster
  true_u <- TrueUscore(p)
  truth <- data.frame(Gene = rep(genes$Gene, length(clusters)), Cluster = rep(clusters, each = n_genes), TrueU = c(true_u))
  truth$UEG <- truth$TrueU > 0.2
  truth$DEG <- (truth$Cluster == genes$Cluster) %in% TRUE | (truth$Cluster == genes$Cluster2) %in% TRUE
  truth$Detection <- base_p

  list(counts = sim$counts, labels = sim$labels, clusters = clusters, truth = truth)
}
