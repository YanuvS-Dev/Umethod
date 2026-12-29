# Scripts of the figures

Every script draws one figure of the paper, or some of its panels. Open `Umethod.Rproj` and run a script from the main folder of the repository. The figures are saved in `analysis_pipeline/output_figures`.

| Script | Figure |
|:---|:---|
| `figure1_B_to_H.R`, `figure1_I.R` | Figure 1. The first script saves the panels together and one by one. It also writes `gene_lists/colon.csv`, the top UEGs that are projected onto the colorectal sections |
| `figure2.R` | Figure 2 |
| `figure3_A_to_C.R`, `figure3_D.R` | Figure 3 |
| `supplementary_figure1.R` | Supplementary Figure 1 |
| `supplementary_figure2_A_to_D.R` | Supplementary Figure 2, panels A to D |
| `supplementary_figure3_A_to_D.R` | Supplementary Figure 3, panels A to D |
| `supplementary_figure4.R` | Supplementary Figure 4, panel C with the section CRC2 |
| `supplementary_figure5.R` | Supplementary Figure 5 and Supplementary Table 3 |

Additional scripts and analysis workflows are available upon request.

## Data

The datasets are public. The scripts read them from `analysis_pipeline/data`, which is not a part of the repository. Other folders can be given in `analysis_pipeline/my_paths.R`.

The single cell datasets are Seurat objects, after the processing that the Methods describe, with the raw counts, the UMAP (`UMAP_on_harmony`) and the cell types (`Celltype`).

| File | Dataset | Raw data |
|:---|:---|:---|
| `ColonSinglecellDataLeeForUmethodPaperFull.rds`, `ColonSinglecellDataLeeForUmethodPaperStroma.rds` | Colorectal cancer, Lee et al. 2020: all cells, and the stromal cells after subclustering | EGAS00001003779, EGAS00001003769 |
| `Cordsscobject.rds` | Breast cancer, Cords et al. 2023 | E-MTAB-10607 |
| `Wuscobject.rds` | Breast cancer, Wu et al. 2021 | EGAS00001005173 |
| `Werbascobject.rds` | PDAC, Werba et al. 2023 | GSE205013 |
| `Pengscobject.rds` | PDAC, Peng et al. 2019 | PRJCA001063, [processed data](https://zenodo.org/records/3969339) |
| `Lungadenocarcinoma_HarmonizedAllCellswithStromaandTcells.rds` | Lung adenocarcinoma, Kim et al. 2020 | GSE131907 |
| `visium_hd/<section>/2um` and `8um`, with the folders `filtered_feature_bc_matrix` and `spatial` | Visium HD sections CRC1, CRC2, CRC5, NAT3 and NAT5 | [10x Genomics](https://www.10xgenomics.com/platforms/visium/product-family/dataset-human-crc), GSE280318 |
| `Kmeans2Files` | K-means clusters of the Loupe Browser | Supplementary Table 2 of the paper |
