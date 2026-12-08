# Merge newly reproduced RDS chunks into a single raw microglia input.
library(Matrix)
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1)
folder <- args[1]
index <- read.csv(file.path(folder, "chunk_index.csv"))
genes <- read.csv(file.path(folder, "gene_annotation.csv"))
chunks <- lapply(file.path(folder, index$file), readRDS)
for (x in chunks) {
  stopifnot(identical(rownames(x$counts), genes$ensembl),
            identical(colnames(x$counts), x$cells$barcodekey))
}
counts <- do.call(cbind, lapply(chunks, function(x) x$counts))
cells <- do.call(rbind, lapply(chunks, function(x) x$cells))
rownames(cells) <- NULL
stopifnot(!anyDuplicated(cells$barcodekey),
          identical(colnames(counts), cells$barcodekey))
saveRDS(list(counts = counts, cells = cells, genes = genes),
        file.path(folder, "microglia_combined.rds"))
writeLines(c(paste("Genes:", nrow(counts)), paste("Nuclei:", ncol(counts)),
             paste("Donors:", length(unique(cells$donor_id))),
             "Unnormalized counts and original frozen metadata retained.",
             "No additional QC, normalization, donor aggregation or DE.",
             capture.output(sessionInfo())), file.path(folder, "PREPARATION_VALIDATION.txt"))
cat("Saved", file.path(folder, "microglia_combined.rds"), "\n")
