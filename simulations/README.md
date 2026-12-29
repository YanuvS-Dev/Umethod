# Simulations

In simulated data the true markers are known, so the genes that each method selects can be compared with the truth.

* **True UEG**: a gene with a detection probability that is more than 20 percentage points higher in the cluster than in every other cluster (a true U-score above 0.2). The truth comes from the probabilities behind the simulation, not from the counts.
* **DEG**: a gene that differs between the clusters. The UEGs are a part of the DEGs.
* **Power**: the proportion of the true UEGs that were selected.
* **FDR**: the proportion of the selected genes that are not true UEGs, averaged over the clusters. An empty list counts as 0.

Cells are simulated as independent observations, without donor or batch effects.

## Simulated datasets

The parameters come from the pancreatic cancer dataset of Peng et al. (2019).

| Simulation | What is simulated | Datasets |
|:---|:---|:---|
| Count model | 6000 genes. Detection probability and expression magnitude are set separately: a detected gene has a count of 1 + a negative binomial number, with a size factor for every cell. 0, 5 or 20 UEGs among 0, 50 or 500 DEGs per cluster. Five clusters of 300 cells, or of 50, 100, 200, 400 and 750 cells | 20 for every setting, 60 with 20 UEGs and unequal clusters |
| Splatter | 6000 genes from the Splatter package. Chosen genes get a new mean, so that their true U-score is known. The same settings, and also half and a quarter of the counts (binomial thinning) | 20 for every setting |
| Detection and magnitude | 2000 genes in five clusters of 300 cells. Genes that differ only in detection, only in magnitude, in both (the same direction or opposite directions), or in detection in two clusters | 10 for every setting |
| One population | 2000 genes and 1500 cells without cell types, clustered with Seurat (resolution 1 and 2). Every selected gene is a false one | 20 |
| Five cell types | 2000 genes and five cell types of 300 cells, tested with the simulated labels and with Seurat clusters of the same data | 20 |
| Real cell types | The mean and the dispersion of every gene come from real cell types, with their proportions in 5000 cells (at least 150 of each). Set N: epithelial cells, T cells, B cells, plasma cells and monocytes/macrophages. Set S5: pericytes, myCAF, iCAF, apCAF and monocytes/macrophages. Tested with the simulated labels and with Seurat clusters of the same data | 5 for every set |

## Methods

| Name in the tables | Selected genes |
|:---|:---|
| `U > 0.2` | U-score above 0.2 |
| `U > 0.2 and PairMax`, `U > 0.2 and z-score test` | The same, with an adjusted p-value below 0.05 |
| `PairMax` | Adjusted p-value below 0.05 |
| `Wilcoxon workflow` | Seurat `FindAllMarkers()`, Bonferroni adjusted p-value below 0.05 and log2 fold change above 2 |
| `Wilcoxon, BH` | Adjusted p-value below 0.05 |
| `COSG` | COSG has no cutoff. It gives as many genes as there are true UEGs (5 or 20). In the real cell types, as many as `U > 0.2` selects in the same cluster |
| `Cepo` | Its own p-values (200 shuffles of the labels), adjusted p-value below 0.05 and a positive statistic |

Adjusted p-values are Benjamini-Hochberg within each cluster, if nothing else is written.

## Results

| File in `results` | Content |
|:---|:---|
| `fdr_and_power.csv` | All settings and methods: selected genes, true UEGs, FDR, power, and the percentage of the clusters with at least one selected gene |
| `supplementary_table5.csv` | Supplementary Table 5 of the paper |
| `auroc.csv` | AUROC of the ranking of every method, mean over the clusters |
| `lists_of_20_genes.csv` | The methods compared at the same number of genes, 20 for every cluster |
| `count_depth.csv` | Splatter with all, half and a quarter of the counts. A new marker has U > 0.2 only after counts were removed |
| `magnitude_and_detection.csv` | Percentage of the genes of every kind that were selected |
| `p_values_by_detection.csv` | p-values below 0.05 in datasets without any difference, by detection probability |
| `p_values_labels_and_clusters.csv` | p-values below 0.05 of genes without a difference, with the simulated labels and with Seurat clusters |

Columns of `fdr_and_power.csv`:

* `Selected`, `True_UEGs`, `False_genes`: means over the clusters.
* `FDR_pct`: without UEGs every selected gene is a false one, so there it is the percentage of the clusters with at least one selected gene.
* `Cells_in_cluster`: `50 to 750` stands for the five sizes together.
* `Other_DEGs_selected_pct`: of the DEGs that are not UEGs, the percentage that was selected.
* `Selected_without_difference_pct`: of the selected genes, the percentage that are not DEGs.
* `Labels`: with Seurat clusters, the true UEGs of a cluster are the UEGs of the cell type that most of its cells come from.
* `Compared_clusters`: all clusters, or only those that share a cell type with another cluster, or only the others.

## Parameters

| File in `parameters` | Content |
|:---|:---|
| `peng_detection_probabilities.csv` | The share of the cells of the Peng dataset that express each gene. The count model draws its detection probabilities from them |
| `splatter_parameters.csv` | Splatter parameters, estimated with `splatEstimate()` from 3000 cells of the Peng dataset, fibroblasts and endothelial cells |

The settings and the seeds are in `functions/settings.R` and in the scripts.

## Run

The packages Seurat, Umethod, COSG, Cepo, splatter and here are needed. Open `Umethod.Rproj` and run the scripts from the main folder of the repository.

| Script | What it does |
|:---|:---|
| `01_parameters_from_real_cells.R` | Makes the two files in `parameters` |
| `02_count_model.R`, `03_splatter.R`, `05_clusters_from_the_same_data.R`, `06_real_cell_types.R` | Simulate the datasets and run all methods |
| `04_magnitude_and_detection.R` | The same, and writes `magnitude_and_detection.csv` |
| `07_cepo_p_values.R` | Cepo with its own p-values. Its shuffles do not fully follow the seed, so a new run gives slightly different numbers |
| `08_fdr_and_power.R`, `09_p_values.R` | Write all other tables in `results` |

The simulated datasets are written to `simulations/raw`, which is not a part of the repository because of its size. A complete run takes days on one computer. Scripts 01, 06 and 07 read the Peng dataset from `simulations/raw/Pengscobject.rds`, a Seurat object with the cell types in `Celltype`.
