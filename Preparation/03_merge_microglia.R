# Run from Repository after the 30 RNA chunks have been prepared.
# This only combines files: no QC, normalization or differential expression.
library(Matrix)

files <- read.csv("chunk_index.csv")$file
stopifnot(length(files) == 30, all(file.exists(files)))
chunks <- lapply(files, readRDS)
gene_ids <- rownames(chunks[[1]]$counts)
for (x in chunks) {
  stopifnot(identical(rownames(x$counts), gene_ids),
            identical(colnames(x$counts), x$cells$barcodekey))
}
counts <- do.call(cbind, lapply(chunks, function(x) x$counts))
cells <- do.call(rbind, lapply(chunks, function(x) x$cells))
rownames(cells) <- NULL
genes <- read.csv("gene_annotation.csv")
stopifnot(identical(colnames(counts), cells$barcodekey),
          !anyDuplicated(cells$barcodekey),
          identical(rownames(counts), genes$ensembl))
microglia <- list(counts = counts, cells = cells, genes = genes)
saveRDS(microglia, "microglia_combined.rds")
cat(nrow(counts), "genes;", ncol(counts), "nuclei;",
    length(unique(cells$donor_id)), "donors\n")
