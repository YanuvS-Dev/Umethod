# The U-method

Umethod is an R package that finds marker genes for cell clusters in single-cell RNA-seq data.

The U-method identifies **uniquely expressed genes (UEGs)**: genes that are expressed in a much higher percentage of the cells of one cluster than of any other cluster. Many methods search for markers by differences in average expression. The U-method looks at how many of the cells express the gene, so its markers are found consistently across the cells of the cluster.

The package takes a clustered Seurat object and returns the top UEGs of each cluster. It works on the raw counts, so no normalization is needed. The UEGs can be used to identify the cell type of each cluster, and for other downstream applications. As an example, we used the average expression of the UEGs in Visium HD samples to map the cell types in the tissue.

**[Tutorial](https://yanuvs-dev.github.io/Umethod/)** | **[Paper](https://doi.org/10.64898/2026.03.31.715470)**

<img src="images/logo.png" alt="The U-method" width="180">

## Install

```r
install.packages("remotes")
remotes::install_github("YanuvS-Dev/Umethod")
```

## Quick start

```r
library(Umethod)

UmethodResults <- FindUniqueMarkers(
  obj = seurat_object,      # a clustered Seurat object
  group_by = "Celltype",    # the column with the clusters, a factor
  Uscore = 0.2,             # the threshold
  n = 5                     # genes for each cluster in gene_set
)

UmethodResults$gene_set         # the top markers of each cluster
UmethodResults$gene_list_long   # U-score, P_in and P_out of all genes
```

The tutorial below explains every step.

## Functions

| Function | What it does |
|:---|:---|
| `FindUniqueMarkers()` | Detection probabilities, U-scores and optional p-values (z-score test or PairMax) for each gene and cluster |
| `CreateImageData()` | Joins the count matrix of a Visium HD section with the positions of the spots |
| `UmethodSignatureMap()` | Average expression of the markers of each cluster in every spot, and the cluster with the highest average |

`MakeVisiumPanels()` draws the maps of `UmethodSignatureMap()`, one for each cluster.

## Tutorial

This tutorial follows the workflow of our [paper](https://doi.org/10.64898/2026.03.31.715470). It finds the UEGs of the cell types in a colorectal cancer dataset, and uses them to map these cell types onto Visium HD tissue sections.

### The U-score

**U-score = P<sub>in</sub> − P<sub>out</sub>**

**P<sub>in</sub>** is the detection probability in the target cluster: the share of its cells with at least one count of the gene. **P<sub>out</sub>** is the highest detection probability in any other cluster.

The U-score ranges from −1 to 1. A value near 1 means that the gene is frequently detected in the cluster, and rarely or never in any other cluster. Scores near 0 indicate low specificity, and negative values mean that the detection probability is higher in another cluster.

We use **U > 0.2** as a practical threshold. Such a gene is detected in a proportion of cells that is more than 20 percentage points higher in the target cluster than in any other cluster. UEG means preferential detection in one cluster, and not that other clusters never express the gene.

The U-score compares detection, and not expression magnitude. When differences in magnitude are relevant, use conventional differential expression approaches, independently or in combination with the U-method.

### 1. Load the example

The example data are a 10% subsample (6,365 cells) of the colorectal cancer dataset of [Lee et al.](https://doi.org/10.1038/s41588-020-0636-z), with cells of tumors and of matched normal mucosa. The full dataset is too large for this repository. The subsample represents all the cell types that we describe for this dataset in our paper (Figure 1F).

```r
library(Umethod)
library(Seurat)
library(ggplot2)
library(cowplot)

options(timeout = 600)   # the file has 71 MB
rds_url <- paste0("https://github.com/YanuvS-Dev/Umethod/raw/master/inst/extdata/",
                  "ColonSinglecellDataLeesUmethodSubsampled10.rds")
seurat_Full <- readRDS(url(rds_url, "rb"))
```

```r
DimPlot(
  object = seurat_Full,
  reduction = "UMAP_on_harmony",
  group.by = "Celltype",
  label = TRUE,
  repel = TRUE
) + NoLegend() + coord_fixed() + ggtitle(NULL)
```

<img src="images/umap-1.png" alt="UMAP of the example with the cell types" width="560">

For your own data you need a Seurat object with a column of cell groups, and this column has to be a factor. The U-method works on any clustering, and also on groups from the metadata. It takes the groups as given, so its results depend on their quality.

### 2. Find the UEGs

```r
UmethodResults <- FindUniqueMarkers(
  obj = seurat_Full,
  group_by = "Celltype",
  Uscore = 0.2,
  n = 5,
  omitCluster = c("Stroma Else", "Small immune/Neuron")
)
```

`omitCluster` is for mixed groups. They express markers of several cell types and do not support a stable identification of UEGs, so they are left out of the calculation of P<sub>out</sub>. Their cells stay in the dataset.

The result has two tables. `gene_set` holds the top `n` UEGs of each cluster, ranked by U-score:

```r
UmethodResults$gene_set
```

| Cluster | UEGs |
|:---|:---|
| CAF | INHBA, CTHRC1, SULF1, COL11A1, PODNL1 |
| Adamdec1 Fibro | ADAMDEC1, HAPLN1, CCL13, SFTA1P, FABP4 |
| General Fibro | OGN, PCOLCE2, PI16, SHISA3, C1QTNF3 |
| Sox6 Fibro | NSG1, HSD17B2, VSTM2A, BMP5, F3 |
| Pericyte | RGS5, NDUFA4L2, COX4I2, NOTCH3, MAP3K7CL |
| Endothelial | ECSCR.1, PLVAP, VWF, PCAT19, CLDN5 |
| Monocyte/Granulocyte | AIF1, TYROBP, FCER1G, LST1, FCGR2A |
| T-cell | CD3D, CD3E, CD2, CD7, TRBC1 |
| B cell | MS4A1, BANK1, TNFRSF13C, CD37, SPIB |
| Plasma | MZB1, DERL3, TNFRSF17, CD27, FAM46C |
| Epithelial | CLDN7, RAB25, SMIM22, CEACAM5, MISP |

`gene_list_long` holds the U-score, P<sub>in</sub> and P<sub>out</sub> of all genes in each cluster:

```r
head(UmethodResults$gene_list_long, 3)
```

```
##     Gene Cluster    Uscore      P_in     P_out      p.value
## 1  INHBA     CAF 0.5480876 0.8636364 0.3155488 1.905825e-09
## 2 CTHRC1     CAF 0.5069112 0.8636364 0.3567251 2.125072e-08
## 3  SULF1     CAF 0.5040062 0.8090909 0.3050847 2.503527e-08
```

An unscaled dot plot shows the top UEGs. The size of a dot is the proportion of the cells that express the gene. The two groups that were left out are in red.

```r
label_color <- ifelse(levels(seurat_Full$Celltype) %in% c("Stroma Else", "Small immune/Neuron"),
                      "red", "black")

DotPlot(
  object = seurat_Full,
  features = c(UmethodResults$gene_set),
  group.by = "Celltype",
  cols = c("lightgrey", "purple3"),
  scale = FALSE
) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
        axis.text.y = element_text(color = label_color),
        legend.position = "top") +
  labs(x = NULL, y = NULL)
```

<img src="images/dotplot-1.png" alt="Dot plot of the top five UEGs of each cluster" width="100%">

### 3. Optional thresholds and tests

**Detection thresholds.** A gene detected in 80% of the cells of its cluster and in 50% of the strongest competing cluster has the same U-score as a gene detected in 30% and 0%. Two optional thresholds separate such genes: `P_in.thersh` is the lowest P<sub>in</sub>, and `P_out.thersh` the highest P<sub>out</sub>. For example, only genes that at most 20% of the cells of any other cluster express:

```r
FindUniqueMarkers(obj = seurat_Full, group_by = "Celltype", Uscore = 0.2,
                  omitCluster = c("Stroma Else", "Small immune/Neuron"),
                  P_out.thersh = 0.2)
```

A gene counts as detected in a cell when its count is above `threshold`, which is 0 by default.

**Statistical tests.** The U-score threshold can be combined with one of two tests. They do not change the ranking by U-score.

| Test | What it evaluates |
|:---|:---|
| `test = "z-score"`, the default | How extreme the U-score of a gene is, relative to all U-scores in the same cluster |
| `test = "PairMax"` | Whether the detection probability is significantly higher in the target cluster than in every other cluster |

For example, the genes with U > 0.2 and an adjusted PairMax p-value below 0.05:

```r
FindUniqueMarkers(obj = seurat_Full, group_by = "Celltype", Uscore = 0.2,
                  omitCluster = c("Stroma Else", "Small immune/Neuron"),
                  test = "PairMax", method = "BH", p.threshold = 0.05)
```

The p-values of the z-score test are approximate measures, and PairMax treats the cells as independent observations. When the clusters were found in the same data, the statistical significance may be overestimated. We therefore use the U-score as the primary criterion.

### 4. Project the UEGs onto Visium HD

The colorectal tissue sections in our paper are public data of [10x Genomics](https://www.10xgenomics.com/platforms/visium/product-family/dataset-human-crc). This example uses the 8 micrometer bins of a normal adjacent sample (NAT5) and of a tumor sample (CRC5).

```r
library(arrow)

counts_matrix <- Read10X("visium_hd/NAT5/8um/filtered_feature_bc_matrix/")
poaraq <- read_parquet("visium_hd/NAT5/8um/spatial/tissue_positions.parquet")

# Counts of the UEGs and the position of every spot
seurat_NAT5 <- CreateImageData(
  counts_matrix = counts_matrix,
  poaraq = poaraq,
  markers = c(UmethodResults$gene_set)
)

# Average expression of the UEGs of each cluster in every spot
map_NAT5 <- UmethodSignatureMap(
  seurat_object = seurat_NAT5,
  gene_set = UmethodResults$gene_set
)

# One map for each cluster. For an exact scale bar see um_per_px in ?MakeVisiumPanels
panels_NAT5 <- MakeVisiumPanels(
  map_NAT5,
  point_size = 0.01,
  scalebar_um = 500,
  labels = sub("Signature.", "", map_NAT5$Classlist, fixed = TRUE)
)
plot_grid(plotlist = panels_NAT5$plots, ncol = 4)
```

The value of a spot is the raw average expression of the top five UEGs of the cluster. Each spot is scored independently, without smoothing, scaling or deconvolution. Only spots with counts are drawn.

The maps below use the UEGs of this 10% example and the 8 micrometer bins. The maps in our paper (Figure 3) use the UEGs of the full dataset and the 2 micrometer bins. On a laptop, from reading the files to the finished picture, the 11 maps took 1.3 minutes for NAT5 (435,773 bins) and 1.9 minutes for CRC5 (541,968 bins). R used up to 9 GB of memory.

<img src="images/visium_NAT5.jpg" alt="Maps of the UEGs, Normal adjacent colon (NAT5)" width="100%">

**Normal adjacent colon (NAT5).** Epithelial cells, plasma cells and ADAMDEC1+ fibroblasts appear in close proximity and form a structured mucosal layer. Scale bar 500 micrometers.

<img src="images/visium_CRC5.jpg" alt="Maps of the UEGs, Colorectal tumor (CRC5)" width="100%">

**Colorectal tumor (CRC5).** The signals are more intermixed and less distinctly layered. Scale bar 500 micrometers.

`map_NAT5$highest_score_data` assigns each spot to the signature with the highest average expression (winner-takes-all).

## Cite

Stein Y, Lavon H, Hindi Malowany M, Arpinati L, Scherz-Shouval R. The U-method: Leveraging expression probability for robust biological marker detection. bioRxiv 2026. <https://doi.org/10.64898/2026.03.31.715470>

## License

GPL-3, see [LICENSE.md](LICENSE.md).
