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
| Count model | 6000 genes in five clusters. Detection probability and expression magnitude are set separately: a detected gene has a count of 1 + a negative binomial number, with a size factor for every cell. The numbers of cells, UEGs and DEGs are in the table of the nine settings below | 20 for each of the settings 1 to 8, 60 for setting 9 |
| Splatter | 6000 genes in five clusters, from the Splatter package. Chosen genes get a new mean, so that their true U-score is known. The numbers of cells, UEGs and DEGs are in the table of the nine settings below. The datasets of settings 3 and 7 are also analyzed with half and with a quarter of their counts (binomial thinning) | 20 for each of the settings 1 to 9 |
| Detection and magnitude | 2000 genes in five clusters of 300 cells. The genes that differ are of five kinds: higher detection, higher magnitude, higher detection and higher magnitude, higher detection and lower magnitude, or higher detection in two clusters. In three settings 5%, 30% or 45% of the genes differ, with a difference of up to 0.5 in the detection probability. In the fourth setting 15% of the genes differ, with a difference of up to 0.7 | 10 for each of the four settings |
| One population | 2000 genes and 1500 cells without cell types. Seurat divides the cells into clusters (resolution 1 and 2), and the methods compare these clusters. Every selected gene is a false one | 20 |
| Five cell types | 2000 genes in five cell types of 300 cells, and 30% of the genes differ. The methods compare the simulated cell types, and then the clusters that Seurat finds in these 1500 cells (resolution 1 and 2) | 20 |
| Real cell types | 5000 cells. The mean and the dispersion of every gene, and the proportions of the cell types, come from real cells of the Peng dataset (at least 150 cells of each type). Set N: epithelial cells, T cells, B cells, plasma cells and monocytes/macrophages. Set S5: pericytes, myCAF, iCAF, apCAF and monocytes/macrophages. The methods compare the simulated cell types, and then the clusters that Seurat finds in these 5000 cells (resolution 1 and 2) | 5 for set N, 5 for set S5 |

The cells of sets N and S5 were also clustered with Seurat (resolution 1 and 2). The genes selected in a Seurat cluster were compared with the true UEGs of the cell type with the greatest overlap. A Seurat cluster can be a whole cell type or only a part of one, so the FDR and power from these clusters (in `fdr_and_power.csv`) are indicative only, and these values are not reported in the paper. The percentages of p-values below 0.05 for genes that do not differ (in `p_values_labels_and_clusters.csv`) do not have this limitation, because these genes are defined without reference to the clusters.

The nine settings of the count model and of Splatter:

| Setting | Cells in the five clusters | UEGs per cluster | DEGs per cluster, UEGs included |
|:---|:---|:---|:---|
| 1 | 300 in each | 0 | 0 |
| 2 | 300 in each | 0 | 50 |
| 3 | 300 in each | 0 | 500 |
| 4 | 300 in each | 5 | 50 |
| 5 | 300 in each | 5 | 500 |
| 6 | 300 in each | 20 | 50 |
| 7 | 300 in each | 20 | 500 |
| 8 | 50, 100, 200, 400 and 750 | 0 | 500 |
| 9 | 50, 100, 200, 400 and 750 | 20 | 500 |

## Methods

| Name in the tables | Selected genes |
|:---|:---|
| `U > 0.2` | U-score above 0.2 |
| `U > 0.2 and PairMax` | U-score above 0.2, and adjusted PairMax p-value below 0.05 |
| `U > 0.2 and z-score test` | U-score above 0.2, and adjusted z-score p-value below 0.05 |
| `PairMax` | Adjusted PairMax p-value below 0.05, without a threshold on the U-score |
| `Wilcoxon workflow` | Seurat `FindAllMarkers()`, Bonferroni adjusted p-value below 0.05 and log2 fold change above 2 |
| `Wilcoxon, BH` | Adjusted one sided Wilcoxon p-value below 0.05, without a threshold on the fold change |
| `COSG` | COSG has no cutoff. In the count model and in Splatter it gives as many genes as there are true UEGs (5 or 20 per cluster). In the real cell types it gives, for each cluster, as many genes as `U > 0.2` selects in that cluster |
| `Cepo` | Cepo's own p-values (200 shuffles of the labels), adjusted p-value below 0.05 and a positive statistic |

The adjusted p-values are Benjamini-Hochberg adjusted within each cluster. Only the Wilcoxon workflow uses the Bonferroni adjustment.

## Results

| File in `results` | Content |
|:---|:---|
| `fdr_and_power.csv` | Count model, Splatter, one population and real cell types, all methods: selected genes, true UEGs, FDR, power, and the percentage of the clusters with at least one selected gene |
| `supplementary_table5.csv` | Supplementary Table 5 of our paper: settings 5 and 7 of the count model, and setting 7 of Splatter |
| `auroc.csv` | Count model and Splatter, settings with UEGs: AUROC of the ranking of every method (the probability that a true UEG is ranked above another gene), mean over the clusters |
| `lists_of_20_genes.csv` | Setting 7 of the count model and of Splatter: the number of true UEGs among the 20 top genes of every method |
| `count_depth.csv` | Settings 3 and 7 of Splatter: genes with U > 0.2 with all, half and a quarter of the counts. A new marker has U > 0.2 only after counts were removed |
| `magnitude_and_detection.csv` | Detection and magnitude: the percentage of the genes of each of the five kinds that are selected by U > 0.2, and by the Wilcoxon test with an adjusted p-value below 0.05 |
| `p_values_by_detection.csv` | Setting 1 of the count model, where no gene differs: the percentage of p-values below 0.05 (z-score test and PairMax), for genes with a low, middle and high detection probability |
| `p_values_labels_and_clusters.csv` | Five cell types and real cell types: the percentage of p-values below 0.05 (z-score test, PairMax and Wilcoxon test) for genes that do not differ, with the simulated cell types and with the clusters of Seurat |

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
| `01_parameters_from_real_cells.R` | Calculates the two files in `parameters` from the Peng dataset |
| `02_count_model.R` | Simulates the datasets of the count model, and runs the U-score, the z-score test, PairMax, the Wilcoxon test, COSG and Cepo on each of them |
| `03_splatter.R` | Simulates the datasets of Splatter, and runs the U-score, the z-score test, PairMax, the Wilcoxon test, COSG and Cepo on each of them |
| `04_magnitude_and_detection.R` | Simulates the datasets of detection and magnitude, runs the U-score and the Wilcoxon test on each of them, and writes `magnitude_and_detection.csv` |
| `05_clusters_from_seurat.R` | Simulates the datasets of one population and of five cell types, clusters the cells with Seurat, and runs the U-score, the z-score test, PairMax and the Wilcoxon test |
| `06_real_cell_types.R` | Simulates the datasets of the real cell types, clusters the cells with Seurat, and runs the U-score, the z-score test, PairMax, the Wilcoxon test and COSG |
| `07_cepo_p_values.R` | Runs Cepo with its own p-values on datasets of the count model, Splatter, one population and the real cell types. Its shuffles do not fully follow the seed, so a new run gives slightly different numbers |
| `08_fdr_and_power.R` | Writes `fdr_and_power.csv`, `supplementary_table5.csv`, `auroc.csv`, `lists_of_20_genes.csv` and `count_depth.csv` |
| `09_p_values.R` | Writes `p_values_by_detection.csv` and `p_values_labels_and_clusters.csv` |

The simulated datasets are written to `simulations/raw`, which is not a part of the repository because of its size. A complete run takes days on one computer. Scripts 01, 06 and 07 read the Peng dataset from `simulations/raw/Pengscobject.rds`, a Seurat object with the cell types in `Celltype`.
