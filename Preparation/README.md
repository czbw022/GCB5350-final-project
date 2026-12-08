# Reproduce the microglia-only input

Run from `Repository` in a terminal:

```text
python -m pip install -r Preparation/requirements_preparation.txt
python Preparation/run_preparation.py
```

If Rscript is not on PATH (as on this Windows machine):

```text
python Preparation/run_preparation.py --rscript "C:/Program Files/R/R-4.4.2/bin/Rscript.exe"
```

Output: `prepared_reproduction/microglia_combined.rds`. The existing combined
input in Repository is not overwritten by the default run. Copy the reproduced
RDS beside your analysis when ready. The notebook reads it with
`readRDS("microglia_combined.rds")`.

## Stages

1. `01_download_mssm_microglia.py`: access the fixed public CELLxGENE H5AD through
   HTTP byte ranges. Select the frozen historical microglia identities, check the
   public cell-type labels, and verify every count row against its fingerprint.
   Export 30 batches (20 donors each; five in the final batch), each containing
   `matrix.mtx`, `metadata.csv`, `features.tsv` and `barcodes.tsv`.
2. `02_mtx_to_rds.R`: convert each MatrixMarket batch to a sparse RDS containing
   `counts` and `cells`, checking gene order and nucleus/metadata alignment.
3. `04_merge_prepared_rds.R`: join matrices by columns and metadata by rows;
   retain gene annotation as `genes` and save the combined microglia RDS.

The result is 34,176 gene features, 112,785 nuclei and 585 donors before additional
course QC. Counts are unnormalized nonnegative integers from an author-processed
single-nucleus dataset, not raw sequencing reads. No new QC, normalization,
donor-level aggregation, DEG filtering or DE is performed by this preparation.

## Original thesis code and reconstructed acquisition

`Original_Thesis/GSE04_snRNA_ANALYSIS.R` is an unchanged copy of the prior thesis
script. Its initial import reads the microglia MatrixMarket export and associates
nucleus metadata. `Original_Thesis/PROVENANCE.json` records its source and SHA-256.
The new converter retains that import/alignment logic without executing the
original script's downstream filtering, gene renaming, normalization or analysis.

The original thesis CELLxGENE download script has not been located. The numbered
Python downloader is a documented reconstruction, not a claim to have recovered
that original script. The earlier `download_public_subset.py`, `prepare_local_rna.R`
and `03_merge_microglia.R` remain as the prior preparation route; use
`run_preparation.py` as the current complete entry point.

## Public source and frozen selection

Fullard et al. (2025): https://doi.org/10.1038/s41597-025-04687-5
Collection: https://cellxgene.cziscience.com/collections/84ce6837-548d-4a1f-919f-0bc0d9a3952f
MSSM dataset: `37a17b78-4864-4a42-b67b-31c00962795a`.
Fixed asset: https://datasets.cellxgene.cziscience.com/bd4f1702-c5c0-4f76-9717-7ffdea263043.h5ad

The current asset contains additional cells and revised annotations. To reproduce
our existing input exactly, selection uses `frozen_cell_manifest.csv.gz`; it does
not take every microglial cell in the current release. Original exported metadata
are preserved from this public-source manifest. Counts must match
`cell_count_fingerprints.csv.gz`. Gene identifiers/order and symbols come from the
frozen `gene_annotation.csv` in Repository. These files must accompany the code.
The pipeline stops on a mismatch rather than silently changing the study population.

## Validation and resuming

An end-to-end synthetic H5AD fixture tests selection, reordering, chunked export,
RDS conversion and merging. The real existing combined input and previous QC
workflow have also been validated separately. A complete fresh network download
has not been executed for this handoff. Earlier source checks established all
historical cell/gene IDs and exact count agreement for 20 sampled nuclei.

`--inspect-only` verifies source identifiers/cell types without downloading count
rows. `--source /path/to/asset.h5ad` can use an already downloaded copy instead of
HTTP. Completed MatrixMarket chunks are reused only if their input identity and
file checksums agree; incomplete chunks are reconstructed. R conversion and merging
can be rerun. Input identities, per-chunk checksums and `RUN_HISTORY.jsonl` document
execution. Downloads may take hours; merging requires enough RAM for the complete
sparse matrix. No new full network download is started merely by generating these scripts.
