# Genes that differ in detection, in magnitude, or in both ####
# Functions only. Needs count_model.R. The same counts as in the count model: a gene is detected
# with a known probability, and if it is detected its count is 1 + a negative binomial number.

kinds <- c("Detection only", "Magnitude only", "Both, same direction", "Both, opposite directions", "Detection in two clusters")

## Five clusters of 300 cells ####
# share_different: share of the genes that differ, split equally into the five kinds
# largest_difference: the detection probability of a gene is higher by 0.2, 0.4, 0.6 or 1 times this number
# highest_p: the highest detection probability
# The counts of the expressing cells are 3 to 5 times higher (or lower, in the opposite direction).

SimulateKinds <- function(share_different, largest_difference, highest_p, seed, real_detection, n_genes = 2000) {
  clusters <- paste0("Cluster", 1:5)

  set.seed(seed + 1)
  base_p <- sample(real_detection, n_genes, replace = TRUE)

  # Genes that no cell expresses are never chosen
  set.seed(seed)
  possible <- which(base_p > 0)
  n <- round(length(possible) * share_different)
  n <- n - n %% length(kinds)
  genes <- data.frame(Gene = paste0("Gene", seq_len(n_genes)), Kind = "none", Cluster = NA_character_, Cluster2 = NA_character_)
  chosen <- sample(possible, n)
  chosen_kinds <- sample(rep(kinds, each = n / length(kinds)))
  genes$Kind[chosen] <- chosen_kinds
  for (kind in kinds) {
    i <- chosen[chosen_kinds == kind]
    genes$Cluster[i] <- sample(clusters, length(i), replace = TRUE)
    if (kind == "Detection in two clusters") genes$Cluster2[i] <- vapply(genes$Cluster[i], function(first) sample(setdiff(clusters, first), 1), "")
  }

  set.seed(seed + 1)
  base_mu <- rlnorm(n_genes, 0.5, 0.8)
  in_detection <- genes$Kind %in% setdiff(kinds, "Magnitude only")
  in_magnitude <- genes$Kind %in% c("Magnitude only", "Both, same direction", "Both, opposite directions")
  difference <- fold <- rep(NA_real_, n_genes)
  difference[in_detection] <- sample(c(0.2, 0.4, 0.6, 1) * largest_difference, sum(in_detection), replace = TRUE)
  fold[in_magnitude] <- runif(sum(in_magnitude), 3, 5)

  p <- matrix(base_p, n_genes, 5, dimnames = list(genes$Gene, clusters))
  mu <- matrix(base_mu, n_genes, 5, dimnames = list(genes$Gene, clusters))
  for (i in which(genes$Kind != "none")) {
    for (cluster in na.omit(c(genes$Cluster[i], genes$Cluster2[i]))) {
      if (in_detection[i]) p[i, cluster] <- min(p[i, cluster] + difference[i], highest_p)
      if (in_magnitude[i]) mu[i, cluster] <- if (genes$Kind[i] == "Both, opposite directions") mu[i, cluster] / fold[i] else mu[i, cluster] * fold[i]
    }
  }

  sim <- DrawCounts(p, mu, rep(300, 5), seed)
  list(counts = sim$counts, labels = sim$labels, clusters = clusters, genes = genes)
}

## One population, without cell types ####

SimulateOnePopulation <- function(n_cells, seed, real_detection, n_genes = 2000) {
  set.seed(seed + 1)
  p <- sample(real_detection, n_genes, replace = TRUE)
  set.seed(seed + 1)
  mu <- rlnorm(n_genes, 0.5, 0.8)

  set.seed(seed + 2)
  size_factor <- rlnorm(n_cells, 0, 0.3)
  detected <- matrix(rbinom(n_genes * n_cells, 1, p), nrow = n_genes)
  counts <- detected * (1L + matrix(rnbinom(n_genes * n_cells, mu = outer(mu, size_factor), size = 2), nrow = n_genes))
  dimnames(counts) <- list(paste0("Gene", seq_len(n_genes)), paste0("Cell", seq_len(n_cells)))
  Matrix::Matrix(counts, sparse = TRUE)
}
