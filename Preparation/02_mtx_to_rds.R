# Convert each exported MatrixMarket batch to a sparse RDS, retaining metadata.
# Adapted from the reading/alignment steps in the original GSE04 thesis R script.
library(Matrix)
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
input <- args[1]
output <- args[2]
dir.create(output, recursive = TRUE, showWarnings = FALSE)
index <- read.csv(file.path(input, "batch_index.csv"))
gene_annotation <- read.csv(file.path(input, "gene_annotation.csv"))
result <- list()
for (i in seq_len(nrow(index))) {
  batch <- file.path(input, index$batch[i])
  counts <- as(readMM(file.path(batch, "matrix.mtx")), "CsparseMatrix")
  cells <- read.csv(file.path(batch, "metadata.csv"), check.names = FALSE)
  features <- read.delim(file.path(batch, "features.tsv"), header = FALSE)$V1
  barcodes <- read.delim(file.path(batch, "barcodes.tsv"), header = FALSE)$V1
  stopifnot(nrow(counts) == length(features), ncol(counts) == length(barcodes),
            identical(as.character(barcodes), cells$barcodekey),
            identical(features, gene_annotation$ensembl),
            all(cells$cell_type == "microglial cell"),
            all(counts@x >= 0), all(counts@x == floor(counts@x)))
  rownames(counts) <- features
  colnames(counts) <- barcodes
  filename <- sprintf("microglia_%03d.rds", i)
  saveRDS(list(counts = counts, cells = cells), file.path(output, filename))
  result[[i]] <- data.frame(file = filename, n_cells = ncol(counts),
                            n_donors = length(unique(cells$donor_id)))
  cat(filename, "converted\n")
}
write.csv(do.call(rbind, result), file.path(output, "chunk_index.csv"), row.names = FALSE)
write.csv(gene_annotation, file.path(output, "gene_annotation.csv"), row.names = FALSE)
