# Splatter ####
# Functions only. Splatter first simulates 6000 genes in five clusters without any difference. Then
# n_ueg genes of every cluster get the mean that gives them a true U-score between 0.2 and 0.7, and
# n_deg - n_ueg other genes get another mean, with a true U-score below 0.2.

library(splatter)
library(SummarizedExperiment)

## Parameters of real cells ####
# Estimated from 3000 cells of the Peng dataset (01_parameters_from_real_cells.R)

SplatterParameters <- function() {
  x <- read.csv(file.path(parameters_dir, "splatter_parameters.csv"))
  setParams(newSplatParams(), update = setNames(as.list(x$Value), x$Parameter))
}

## Five clusters without any difference ####
# The real cells had more genes, so the total count of a cell is lowered by the same ratio. No extra
# dropout is added.

SplatterWithoutDifference <- function(cluster_sizes, seed, parameters, n_genes = 6000) {
  parameters <- setParams(
    parameters,
    nGenes = n_genes, batchCells = sum(cluster_sizes),
    group.prob = cluster_sizes / sum(cluster_sizes),
    de.prob = 0, de.downProb = 0.5, de.facLoc = log(4), de.facScale = 0.8,
    dropout.type = "none", seed = seed,
    lib.loc = parameters@lib.loc + log(n_genes / parameters@nGenes)
  )
  splatSimulate(parameters, method = "groups", verbose = FALSE)
}

## Detection probability ####
# A count of Splatter is negative binomial with the mean BaseCellMeans and the dispersion BCV^2, so
# Pr(count > 0) = 1 - (1 + mean x BCV^2)^(-1 / BCV^2)

DetectionProbability <- function(means, bcv) 1 - (1 + means * bcv^2)^(-1 / bcv^2)

# Mean detection probability of every gene in every cluster
DetectionInClusters <- function(means, bcv, labels, clusters) {
  detection <- DetectionProbability(means, bcv)
  sapply(clusters, function(i) rowMeans(detection[, labels == i, drop = FALSE]))
}

# The factor for the means of a gene that gives the wanted detection probability
max_factor <- 1e4
FactorForDetection <- function(means, bcv, wanted) {
  wanted <- min(max(wanted, 1e-6), 1 - 1e-9)
  Difference <- function(log_factor) mean(DetectionProbability(means * exp(log_factor), bcv)) - wanted
  if (Difference(log(1e-6)) > 0) return(1e-6)
  if (Difference(log(max_factor)) < 0) return(max_factor)
  exp(uniroot(Difference, interval = c(log(1e-6), log(max_factor)))$root)
}

## One dataset ####

SimulateSplatter <- function(n_ueg, n_deg, cluster_sizes, seed, parameters) {
  set.seed(seed)
  sim <- SplatterWithoutDifference(cluster_sizes, seed, parameters)
  clusters <- paste0("Cluster", seq_along(cluster_sizes))
  labels <- clusters[as.integer(gsub("Group", "", colData(sim)$Group))]
  genes <- rowData(sim)$Gene
  means <- as.matrix(assays(sim)$BaseCellMeans)
  bcv <- as.matrix(assays(sim)$BCV)
  rownames(means) <- rownames(bcv) <- genes

  detection <- DetectionInClusters(means, bcv, labels, clusters)
  highest_detection <- DetectionInClusters(means * max_factor, bcv, labels, clusters)

  factors <- matrix(1, length(genes), length(clusters), dimnames = list(genes, clusters))
  kind <- matrix("none", length(genes), length(clusters), dimnames = list(genes, clusters))

  # UEGs. A gene is chosen for one cluster only
  UEGs <- character(0)
  for (cluster in clusters) {
    if (n_ueg == 0) next
    cells <- labels == cluster
    p_out <- apply(detection[, clusters != cluster, drop = FALSE], 1, max)
    highest_u <- highest_detection[, cluster] - p_out
    possible <- setdiff(genes[detection[, cluster] <= 0.75 & highest_u >= 0.2], UEGs)
    chosen <- sample(possible, n_ueg)
    UEGs <- c(UEGs, chosen)

    true_u <- runif(n_ueg, 0.2, pmin(0.7, 0.95 - p_out[chosen], highest_u[chosen]))
    p_in <- pmin(p_out[chosen] + true_u, 0.95)
    for (i in seq_along(chosen)) factors[chosen[i], cluster] <- FactorForDetection(means[chosen[i], cells], bcv[chosen[i], cells], p_in[i])
    kind[chosen, cluster] <- "UEG"
  }

  # The other DEGs. The factor is log normal, up or down, and is drawn again (up to 10 times) if the
  # true U-score would reach 0.2
  for (cluster in clusters) {
    if (n_deg - n_ueg == 0) next
    cells <- labels == cluster
    for (gene in sample(setdiff(genes, UEGs), n_deg - n_ueg)) {
      p_out <- max(detection[gene, clusters != cluster])
      for (attempt in 1:10) {
        new_factor <- rlnorm(1, meanlog = log(4), sdlog = 0.8)
        if (runif(1) < 0.5) new_factor <- 1 / new_factor
        if (mean(DetectionProbability(means[gene, cells] * new_factor, bcv[gene, cells])) - p_out < 0.2) break
      }
      factors[gene, cluster] <- new_factor
      kind[gene, cluster] <- "other DEG"
    }
  }

  # New counts for the genes with a new mean
  new_means <- means * factors[, labels]
  counts <- as.matrix(assays(sim)$counts)
  rownames(counts) <- genes
  changed <- which(factors != 1, arr.ind = TRUE)
  for (gene in unique(genes[changed[, 1]])) {
    cell_means <- rgamma(ncol(counts), shape = 1 / bcv[gene, ]^2, scale = new_means[gene, ] * bcv[gene, ]^2)
    counts[gene, ] <- rpois(ncol(counts), cell_means)
  }

  # The truth, one row for every gene in every cluster
  detection <- DetectionInClusters(new_means, bcv, labels, clusters)
  true_u <- detection
  for (cluster in clusters) true_u[, cluster] <- detection[, cluster] - apply(detection[, clusters != cluster, drop = FALSE], 1, max)
  truth <- data.frame(Gene = rep(genes, length(clusters)), Cluster = rep(clusters, each = length(genes)), TrueU = c(true_u))
  truth$UEG <- c(kind) == "UEG"
  truth$DEG <- c(kind) != "none"
  # Genes that reach a true U-score of 0.2 but were not chosen as UEGs are left out of the tables
  truth$LeftOut <- truth$Gene %in% setdiff(truth$Gene[truth$TrueU >= 0.2], UEGs)

  list(counts = counts, labels = labels, clusters = clusters, truth = truth)
}

## Fewer counts ####
# Every count is replaced by a binomial number: Binomial(count, share)

FewerCounts <- function(counts, share, seed) {
  set.seed(seed)
  matrix(rbinom(length(counts), counts, share), nrow = nrow(counts), dimnames = dimnames(counts))
}
