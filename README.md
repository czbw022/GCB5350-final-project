# Microglial RNA–plasma correspondence in Alzheimer’s disease

This project asks whether Alzheimer’s disease (AD)-associated changes in microglial gene expression correspond to changes in the encoded plasma proteins. `Final_Project_Analysis_Code.R` performs nucleus-level quality control, donor-level pseudobulk differential expression, gene–protein matching and Spearman correlation analysis. The brain and plasma measurements come from separate participants; each correlation observation is a gene–protein pair.

## Data sources

- **Brain RNA:** the MSSM single-nucleus dataset from Fullard et al. (2025), *Population-scale cross-disorder atlas of the human prefrontal cortex at single-cell resolution* ([DOI](https://doi.org/10.1038/s41597-025-04687-5)).
  - Original [CELLxGENE collection](https://cellxgene.cziscience.com/collections/84ce6837-548d-4a1f-919f-0bc0d9a3952f).
  - MSSM dataset ID: `37a17b78-4864-4a42-b67b-31c00962795a`.
  - Exact original [H5AD download URL](https://datasets.cellxgene.cziscience.com/bd4f1702-c5c0-4f76-9717-7ffdea263043.h5ad).
  - The prepared microglial subset contains raw counts, metadata and gene annotations for 112,785 nuclei from 585 donors before the additional QC in this project. Preparation scripts and the frozen subset manifest are documented in [Preparation/README.md](Preparation/README.md).
- **Plasma proteins:** Imam et al. (2025), *The Global Neurodegeneration Proteomics Consortium: biomarker and drug target discovery for common neurodegenerative diseases and aging*, DOI: [10.1038/s41591-025-03834-0](https://doi.org/10.1038/s41591-025-03834-0). The analysis uses the public workbook `41591_2025_3834_MOESM3_ESM.xlsx`, worksheet `SuppTbl5`, including weighted standardized AD effects (`Avg_StdBeta_weighted_AD`), reported FDR values and assay-to-gene annotations. No restricted participant-level plasma data are required.

## Files and CoCalc setup

Expected layout in CoCalc (`~` is `/home/user`):

```text
/home/user/
├── Final_Project_Analysis_Code.R
└── P00_Final_Project_Data/
    ├── microglia_combined.rds              # Raw counts, nucleus metadata and genes
    ├── pre_QC_intermediate.RDS             # Seurat object before additional QC
    ├── microglia_pseudobulk.rds            # Prepared donor-level pseudobulk Seurat object
    └── 41591_2025_3834_MOESM3_ESM.xlsx      # Published plasma summary statistics
```

**Note for graders:** CoCalc memory constraints caused object creation to terminate. The intermediate Seurat objects were therefore created locally and uploaded. The CoCalc/submission version reads these objects with `readRDS()` instead of recreating them with `CreateSeuratObject()`. It still performs QC, donor aggregation and downstream analysis. Unneeded large objects are repeatedly removed with `rm()` followed by `gc()`, or else Cocalc will crash. The script already implements this, and it has run from start to finish when I ran it.

The large RDS files are not a part of this github repo. Use the prepared files in the designated course CoCalc final project data folder. The local preparation version of the analysis script creates the intermediates; the CoCalc version loads them.

## Run the analysis

Required R packages: `Matrix`, `dplyr`, `ggplot2`, `Seurat`, `edgeR` and `readxl`. The pre-specificed seed is 925.

To execute the main analysis script:
```bash
Rscript ~/Final_Project_Analysis_Code.R
```

In cocalc, the script’s first line will set working directory to P00_Final_Project_Data, read in the intermediate and input data files from there and produce all the outputs into the same folder.

## Workflow and outputs

1. Retain nuclei with >250 detected genes, >500 counts and <5% mitochondrial counts; retain donors aged ≥60 with ≥50 retained nuclei.
2. Sum counts by donor. Filter low-expression genes, apply TMM normalization and test AD versus control using edgeR quasi-likelihood models adjusted for continuous age and sex. RNA significance uses FDR <0.05.
3. Retain plasma records with finite effects and a single assay per gene annotation, then match to RNA effects by gene symbol.
4. Calculate Spearman correlations across all matched pairs and subsets significant in RNA, plasma or both. Correlation p-values are nominal; plasma significance uses the published FDR.

Here are the script outputs that will be saved to the final project data folder:

- `MSSM Microglia DE Results.csv`: RNA effects and differential-expression statistics.
- `GNPC Plasma Protein Effects.csv`: filtered published plasma effects and annotations.
- `Plasma-Brain Differential Merged.csv`: matched RNA–protein effects.
- **`RNA_plasma_correspondence.png`**: item of merit / main figure, showing matched effects, a linear fit and the Spearman correlation.

## Preparation
The "Preparation" folder contains the codex-compiled code from my previous research that will convert a downloaded .h5ad file from CellxGene into microglia_combined.rds that is used to initiate this project. This code is included here for reproducibility purposes, if the graders would like to understand how the microglia_combined.rds file was generated, but is outside the scope of this project.
