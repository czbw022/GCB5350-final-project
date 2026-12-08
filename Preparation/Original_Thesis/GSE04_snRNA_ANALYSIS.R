library(Seurat)
library(hdf5r)
library(readxl)
library(harmony)
library(scDblFinder)
library(glmGamPoi)
library(SingleCellExperiment)
library(scran)
library(dplyr)
library(tidyr)
library(edgeR)
library(limma)
library(dorothea)
library(viper)
library(readr)
library(SeuratDisk)
library(tibble)
library(HGNChelper)
library(biomaRt)





setwd("D:/Senior Thesis Results/GSE04")
################################################################################
##### Step 1: Reading in metadata, snRNA-seq matrix #####
################################################################################

library(Matrix)
library(Seurat)

m <- readMM("GSE04_MG_mtx/matrix.mtx")

barcodes <- read.delim("GSE04_MG_mtx/barcodes.tsv", header = FALSE)$V1
features <- read.delim("GSE04_MG_mtx/features.tsv", header = FALSE)$V1

rownames(m) <- features
colnames(m) <- barcodes

obj <- CreateSeuratObject(counts = m, project = "GSE04_MG")

meta <- read.csv("GSE04_MG_mtx/metadata.csv", row.names = 1, check.names = FALSE)
obj <- AddMetaData(obj, meta[colnames(obj), , drop = FALSE])

table(obj$disease)

obj$disease <- ifelse(obj$disease == "normal", "Ctrl", "AD")





### Here we realized that the gene names of this dataset is in ENSG and not HGC, so need to convert
mart <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")

# Function to convert genes in batches
convert_genes_batch <- function(gene_ids, batch_size = 500) {
  
  n_genes <- length(gene_ids)
  n_batches <- ceiling(n_genes / batch_size)
  
  cat(sprintf("Converting %d genes in %d batches...\n", n_genes, n_batches))
  
  results_list <- list()
  
  for (i in 1:n_batches) {
    
    start_idx <- (i - 1) * batch_size + 1
    end_idx <- min(i * batch_size, n_genes)
    
    batch_genes <- gene_ids[start_idx:end_idx]
    
    cat(sprintf("  Batch %d/%d: genes %d-%d...", i, n_batches, start_idx, end_idx))
    
    # Try with error handling
    batch_result <- tryCatch({
      getBM(
        attributes = c("ensembl_gene_id", "hgnc_symbol"),
        filters = "ensembl_gene_id",
        values = batch_genes,
        mart = mart
      )
    }, error = function(e) {
      cat(" FAILED, retrying...\n")
      Sys.sleep(5)  # Wait before retry
      getBM(
        attributes = c("ensembl_gene_id", "hgnc_symbol"),
        filters = "ensembl_gene_id",
        values = batch_genes,
        mart = mart
      )
    })
    
    results_list[[i]] <- batch_result
    cat(" Done\n")
    
    # Small delay between batches to avoid rate limiting
    Sys.sleep(1)
  }
  
  # Combine all batches
  all_results <- dplyr::bind_rows(results_list)
  
  cat(sprintf("Total conversions: %d/%d\n", nrow(all_results), n_genes))
  
  return(all_results)
}

# Use it
conv <- convert_genes_batch(genes, batch_size = 500)

# map symbols
symbol_map <- setNames(conv$hgnc_symbol, conv$ensembl_gene_id)
new_names <- symbol_map[genes]
new_names[new_names == ""] <- NA

# drop any Ensembl IDs that don't map to a standard gene ID
DefaultAssay(obj) <- "RNA"
keep <- !is.na(new_names)
obj <- obj[keep, ]
new <- new_names[keep]
new <- make.unique(new)
dimnames(obj) <- list(new, colnames(obj))

### Appending Meta Data:
obj@meta.data$sample_id <- obj$donor_id


obj$Diagnosis <- obj$disease

obj$Sex <- obj$sex
obj$Age <- substr(obj$development_stage,1,2)

table(obj$Age)

saveRDS(obj, "GSE04 RNA MG Raw.rds")





################################################################################
########################## Step 2: Quality Control #############################
################################################################################

# 1) Retain only cells with >500 UMI & <5% mitochondrial genes, 

obj[["percent.mt"]] <- PercentageFeatureSet(obj, "^MT-")
# obj[["percent.ribo"]] <- PercentageFeatureSet(obj, "^RPL|^RPS")

# 2) Identify Doublets
sce <- as.SingleCellExperiment(obj)
sce <- scDblFinder(sce)
obj$doublet <- colData(sce)$scDblFinder.class == "doublet"

# 3) QC filter (borrowed from Sun et al)
# >500 UMI, < 5% mitochondrial DNA, not a doublet, genes expressed in >50 cells

# stats::ecdf(obj$percent.mt)(5) # -> 0.9932492
obj <- subset(obj, subset = nCount_RNA > 500 &
                percent.mt < 5 & !doublet)

counts_mat <- GetAssayData(obj, layer = "counts", assay = "RNA")
genes_keep <- rowSums(counts_mat > 0) >= 50

obj <- obj[genes_keep, ]

saveRDS(obj, "GSE04 RNA MG Filtered.RDS")

#obj <- readRDS("GSE03 RNA MG Filtered.RDS")
# obj$Age <- as.numeric(substr(obj$development_stage, 1, 2))
# table(obj$sample_id)
# table(obj$Diagnosis)
# table(obj$Age)
# obj$Sex <- obj$sex
# table(obj$Age)
# saveRDS(obj, "Fullard_2025_MSSM.RDS")

################################################################################
##### Step 4: Generating MG4, MG8 scoring #####
################################################################################

ref <- readRDS("D:/Senior Thesis Results/GSE214979/Normalized Sun Dataset.RDS")

obj_mg <- readRDS("GSE04 RNA MG Filtered.RDS")

options(future.globals.maxSize = 4000 * 1024^2)
obj_mg <- SCTransform(obj_mg, assay = "RNA", verbose = FALSE)

common_genes <- intersect(rownames(ref), rownames(obj_mg))
obj_mg <- subset(obj_mg, features = common_genes)

DefaultAssay(ref) <- "SCT"

# 4) Use FindTransferAnchors to find similarly expressed markers and transfer MG Cluster label
anchors <- FindTransferAnchors(
  reference           = ref,
  query               = obj_mg,
  normalization.method = "SCT",
  reference.reduction  = "pca",
  dims                 = 1:50
)

# Transfer Sun clusters 0–15 to obj_mg
pred <- TransferData(
  anchorset = anchors,
  refdata   = ref$seurat_clusters,
  dims      = 1:50
)

obj_mg <- AddMetaData(obj_mg, pred)
Idents(obj_mg) <- "predicted.id"

obj_filt <- subset(obj_mg, prediction.score.max > 0.6)
obj_mg4 <- subset(obj_filt, predicted.id == "4")
table(obj_mg4$disease, obj_mg4$donor_id)

obj_mg4$sample_id <- substr(obj_mg4$sample_id, 8, nchar(obj_mg4$sample_id))

df <- as.data.frame(table(obj_mg4$disease, obj_mg4$sample_id)) %>% filter(Freq > 10)

df %>% group_by(Var1) %>% mutate(counts = n())

write.csv(as.vector(obj_mg$prediction.score.max), "GSE04 Prediction Score.csv")
write.csv(as.vector(subset(obj_mg, predicted.id == "4")$prediction.score.max), "GSE04 Prediction Score MG4.csv")

obj_mg4vsmg0 <- subset(obj_filt, predicted.id %in% c("4", "0"))
saveRDS(obj_mg4vsmg0, "Fullard_2025_MSSM_Labelled.RDS")











################################################################################
# MSSM Validation Analysis
# 
# Purpose: Validate Top TFs from meta-analysis using donor-level stratified
#          analysis in the Fullard_2025 MSSM cohort
#
# Input: Seurat object with MG0 and MG4 cells from ~100+ AD and Control donors
# Output: Statistical validation of TF activity differences between AD and Control
################################################################################

library(Seurat)
library(dplyr)
library(tidyr)
library(tibble)
library(edgeR)
library(limma)
library(dorothea)
library(viper)

################################################################################
# Helper Functions
################################################################################

################################################################################
# MSSM Validation Analysis
# 
# Purpose: Validate Top TFs from meta-analysis using donor-level stratified
#          analysis in the Fullard_2025 MSSM cohort
#
# Input: Seurat object with MG0 and MG4 cells from ~100+ AD and Control donors
# Output: Statistical validation of TF activity differences between AD and Control
################################################################################

library(Seurat)
library(dplyr)
library(tidyr)
library(tibble)
library(edgeR)
library(limma)
library(dorothea)
library(viper)

################################################################################
# Helper Functions
################################################################################

#' Build DoRothEA regulons
build_regulons <- function(sig, conf_set = c("A", "B", "C"), minsize = 10L) {
  
  data(dorothea_hs, package = "dorothea", envir = environment())
  
  regulons_df <- subset(dorothea_hs, confidence %in% conf_set)
  regulons_df_sub <- subset(regulons_df, target %in% names(sig))
  
  reg_all <- dorothea::df2regulon(regulons_df_sub)
  
  reg_keep <- list()
  for (tf_name in names(reg_all)) {
    r <- reg_all[[tf_name]]
    if (length(r$tfmode) >= minsize) {
      class(r) <- "regulon"
      reg_keep[[tf_name]] <- r
    }
  }
  
  list(reg_keep = reg_keep, regulons_df_sub = regulons_df_sub)
}

################################################################################
# Main Validation Function
################################################################################

#' Run MSSM validation analysis
#'
#' @param seurat_obj Seurat object containing MG0 and MG4 cells
#' @param top_tfs Character vector of TF names to validate (from meta-analysis)
#' @param diagnosis_col Column name for AD/Ctrl labels (default: "disease")
#' @param donor_col Column name for donor ID (default: "sample_id")
#' @param predicted_id_col Column name for MG cluster prediction (default: "predicted.id")
#' @param prediction_score_col Column name for prediction score (default: "prediction.score.max")
#' @param score_threshold Minimum prediction score to keep cells (default: 0.6)
#' @param min_cells Minimum cells required per donor per state (default: 10)
#' @param covariates Character vector of covariate column names (default: NULL)
#' @param test_type Statistical test: "wilcox", "lm", or "both" (default: "both")
#' @param output_dir Directory to save results (default: "MSSM_Validation")
#' @param conf_set DoRothEA confidence levels (default: c("A", "B", "C"))
#' @param minsize Minimum regulon size (default: 10)
#' @param verbose Print progress messages (default: TRUE)
#'
#' @return List containing:
#'   - donor_nes: Data frame with per-donor NES values
#'   - test_wilcox: Wilcoxon test results (if test_type includes "wilcox")
#'   - test_lm: Linear model results (if test_type includes "lm")
#'   - summary_stats: Summary statistics by group
#'
#' @export
run_mssm_validation <- function(
    seurat_obj,
    top_tfs,
    diagnosis_col = "disease",
    donor_col = "sample_id",
    predicted_id_col = "predicted.id",
    prediction_score_col = "prediction.score.max",
    score_threshold = 0.6,
    min_cells = 10L,
    covariates = NULL,
    test_type = "both",
    output_dir = "MSSM_Validation",
    conf_set = c("A", "B", "C"),
    minsize = 10L,
    verbose = TRUE
) {
  
  if (verbose) {
    cat("\n")
    cat(strrep("=", 80), "\n")
    cat("MSSM VALIDATION ANALYSIS\n")
    cat(strrep("=", 80), "\n")
  }
  
  # Create output directory
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  
  # ============================================================================
  # Step 1: Filter and prepare data
  # ============================================================================
  
  if (verbose) cat("\n[Step 1] Filtering data...\n")
  
  # Join layers if needed
  #seurat_obj <- JoinLayers(seurat_obj)
  
  # Filter by prediction score (use drop = TRUE to get vector)
  obj_filt <- seurat_obj[, seurat_obj[[prediction_score_col, drop = TRUE]] > score_threshold]
  
  if (verbose) {
    cat(sprintf("  After score filter (>%.2f): %d cells\n", 
                score_threshold, ncol(obj_filt)))
  }
  
  # Filter to MG0 and MG4 only (use drop = TRUE to get vector)
  obj_mg <- obj_filt[, obj_filt[[predicted_id_col, drop = TRUE]] %in% c("0", "4")]
  
  if (verbose) {
    cat(sprintf("  After MG0/MG4 filter: %d cells\n", ncol(obj_mg)))
    cluster_counts <- table(obj_mg[[predicted_id_col, drop = TRUE]])
    cat(sprintf("    MG0: %d | MG4: %d\n",
                cluster_counts["0"],
                cluster_counts["4"]))
  }
  
  # Check required columns exist
  required_cols <- c(diagnosis_col, donor_col, predicted_id_col)
  missing_cols <- setdiff(required_cols, colnames(obj_mg@meta.data))
  
  if (length(missing_cols) > 0) {
    stop(sprintf("Missing required columns: %s", 
                 paste(missing_cols, collapse = ", ")))
  }
  
  # Check diagnosis values
  diagnosis_vals <- unique(obj_mg[[diagnosis_col, drop = TRUE]])
  if (!all(c("AD", "Ctrl") %in% diagnosis_vals)) {
    stop(sprintf("Expected 'AD' and 'Ctrl' in %s, found: %s",
                 diagnosis_col, paste(diagnosis_vals, collapse = ", ")))
  }
  
  # ============================================================================
  # Step 2: Identify valid donors
  # ============================================================================
  
  if (verbose) cat("\n[Step 2] Identifying donors with sufficient cells...\n")
  
  # Count cells per donor per state
  donor_counts <- obj_mg@meta.data %>%
    dplyr::group_by(!!sym(donor_col), !!sym(diagnosis_col), !!sym(predicted_id_col)) %>%
    dplyr::summarise(n_cells = n(), .groups = "drop") %>%
    tidyr::pivot_wider(
      names_from = !!sym(predicted_id_col),
      values_from = n_cells,
      values_fill = 0
    ) %>%
    dplyr::rename(MG0 = `0`, MG4 = `4`)
  
  # Filter to donors with sufficient cells in BOTH states
  valid_donors <- donor_counts %>%
    dplyr::filter(MG0 >= min_cells & MG4 >= min_cells)
  
  if (verbose) {
    cat(sprintf("  Donors with >=%d MG0 and >=%d MG4 cells:\n", min_cells, min_cells))
    donor_summary <- valid_donors %>%
      dplyr::group_by(!!sym(diagnosis_col)) %>%
      dplyr::summarise(
        n_donors = n(),
        median_MG0 = median(MG0),
        median_MG4 = median(MG4),
        .groups = "drop"
      )
    print(as.data.frame(donor_summary))
  }
  
  if (nrow(valid_donors) < 10) {
    stop(sprintf("Only %d donors meet criteria. Need at least 10.", 
                 nrow(valid_donors)))
  }
  
  # ============================================================================
  # Step 3: Run per-donor analysis
  # ============================================================================
  
  if (verbose) {
    cat("\n[Step 3] Running per-donor MG4 vs MG0 analysis...\n")
    cat(sprintf("  Processing %d donors...\n", nrow(valid_donors)))
  }
  
  donor_results <- list()
  n_donors <- nrow(valid_donors)
  
  for (i in 1:n_donors) {
    
    donor_id <- valid_donors[[donor_col]][i]
    donor_dx <- valid_donors[[diagnosis_col]][i]
    
    if (verbose && (i %% 10 == 0 || i == 1 || i == n_donors)) {
      cat(sprintf("    Donor %d/%d: %s (%s)\n", i, n_donors, donor_id, donor_dx))
    }
    
    tryCatch({
      
      # Subset to this donor
      donor_cells <- obj_mg[, obj_mg[[donor_col, drop = TRUE]] == donor_id]
      
      # Build metadata
      meta <- donor_cells@meta.data %>%
        tibble::rownames_to_column("cell") %>%
        dplyr::transmute(
          cell = cell,
          donor = as.character(!!sym(donor_col)),
          state = as.character(!!sym(predicted_id_col)),
          diagnosis = as.character(!!sym(diagnosis_col))
        )
      
      # Pseudobulk aggregation
      meta_mg4 <- meta %>%
        dplyr::filter(state == "4") %>%
        dplyr::mutate(group = "MG4")
      
      meta_mg0 <- meta %>%
        dplyr::filter(state == "0") %>%
        dplyr::mutate(group = "MG0")
      
      meta_pb <- dplyr::bind_rows(meta_mg4, meta_mg0)
      
      # Get counts
      cts <- GetAssayData(donor_cells, assay = "RNA", layer = "counts")
      cts2 <- cts[, meta_pb$cell, drop = FALSE]
      
      # Convert to dense if sparse
      if (inherits(cts2, "dgCMatrix") || inherits(cts2, "sparseMatrix")) {
        cts2 <- as.matrix(cts2)
      }
      
      # Aggregate by group
      pb <- t(rowsum(t(cts2), group = meta_pb$group))
      
      # Simple log2 fold change (MG4 vs MG0)
      # Add pseudocount to avoid log(0)
      log2fc <- log2((pb[, "MG4"] + 1) / (pb[, "MG0"] + 1))
      
      # Create gene signature
      sig <- setNames(log2fc, rownames(pb))
      sig <- sort(sig, decreasing = TRUE)
      
      # Build regulons
      reg_obj <- build_regulons(sig, conf_set = conf_set, minsize = minsize)
      reg_keep <- reg_obj$reg_keep
      
      if (length(reg_keep) == 0) {
        if (verbose) cat(sprintf("      WARNING: No regulons for donor %s\n", donor_id))
        next
      }
      
      # Run msVIPER
      mrs <- viper::msviper(
        ges = sig,
        regulon = reg_keep,
        minsize = minsize,
        verbose = FALSE
      )
      
      nes <- mrs$es$nes
      pval <- mrs$es$p.value
      
      # Store results
      donor_results[[donor_id]] <- data.frame(
        donor = donor_id,
        diagnosis = donor_dx,
        TF = names(nes),
        NES = as.numeric(nes),
        p_value = as.numeric(pval),
        n_MG0 = nrow(meta_mg0),
        n_MG4 = nrow(meta_mg4),
        stringsAsFactors = FALSE
      )
      
    }, error = function(e) {
      if (verbose) {
        cat(sprintf("      ERROR processing donor %s: %s\n", donor_id, e$message))
      }
    })
  }
  
  # Combine results
  if (verbose) cat("\n[Step 4] Combining results...\n")
  
  donor_nes_all <- dplyr::bind_rows(donor_results)
  
  if (nrow(donor_nes_all) == 0) {
    stop("No donors processed successfully. Check data quality.")
  }
  
  # Save per-donor results
  write.csv(donor_nes_all, 
            file.path(output_dir, "donor_nes_all_TFs.csv"),
            row.names = FALSE)
  
  if (verbose) {
    cat(sprintf("  Total donor × TF observations: %d\n", nrow(donor_nes_all)))
    cat(sprintf("  Unique donors: %d\n", length(unique(donor_nes_all$donor))))
    cat(sprintf("  Unique TFs: %d\n", length(unique(donor_nes_all$TF))))
  }
  
  # ============================================================================
  # Step 5: Filter to Top TFs
  # ============================================================================
  
  if (verbose) cat("\n[Step 5] Filtering to Top TFs...\n")
  
  donor_nes <- donor_nes_all %>%
    dplyr::filter(TF %in% top_tfs)
  
  if (verbose) {
    cat(sprintf("  Top TFs to validate: %d\n", length(top_tfs)))
    cat(sprintf("  TFs with data: %d\n", length(unique(donor_nes$TF))))
    
    missing_tfs <- setdiff(top_tfs, unique(donor_nes$TF))
    if (length(missing_tfs) > 0) {
      cat(sprintf("  WARNING: Missing data for %d TFs: %s\n",
                  length(missing_tfs),
                  paste(head(missing_tfs, 5), collapse = ", ")))
    }
  }
  
  # Save top TF results
  write.csv(donor_nes,
            file.path(output_dir, "donor_nes_top_TFs.csv"),
            row.names = FALSE)
  
  # ============================================================================
  # Step 6: Add covariates
  # ============================================================================
  
  if (!is.null(covariates) && length(covariates) > 0) {
    
    if (verbose) cat("\n[Step 6] Adding covariates...\n")
    
    # Check if covariates exist in Seurat object
    available_covs <- intersect(covariates, colnames(obj_mg@meta.data))
    missing_covs <- setdiff(covariates, colnames(obj_mg@meta.data))
    
    if (length(missing_covs) > 0) {
      if (verbose) {
        cat(sprintf("  WARNING: %d covariates not found in Seurat object:\n", 
                    length(missing_covs)))
        cat(paste("   ", missing_covs, collapse = "\n"), "\n")
      }
    }
    
    if (length(available_covs) == 0) {
      if (verbose) {
        cat("  ERROR: No covariates found! Skipping covariate addition.\n")
        cat("  Available columns in Seurat object:\n")
        cat(paste("   ", head(colnames(obj_mg@meta.data), 20), collapse = "\n"), "\n")
        cat("  ...\n")
      }
    } else {
      
      if (verbose) {
        cat(sprintf("  Found %d covariates: %s\n", 
                    length(available_covs),
                    paste(available_covs, collapse = ", ")))
      }
      
      # Extract unique donor metadata
      donor_meta <- obj_mg@meta.data %>%
        dplyr::group_by(!!sym(donor_col)) %>%
        dplyr::slice(1) %>%
        dplyr::ungroup() %>%
        dplyr::select(!!sym(donor_col), !!sym(diagnosis_col), all_of(available_covs))
      
      # Rename to match donor_nes
      donor_meta <- donor_meta %>%
        dplyr::rename(donor = !!sym(donor_col), diagnosis = !!sym(diagnosis_col))
      
      # Check dimensions before join
      if (verbose) {
        cat(sprintf("  Donor metadata extracted: %d donors × %d columns\n",
                    nrow(donor_meta), ncol(donor_meta)))
      }
      
      # Join with donor_nes
      n_before <- ncol(donor_nes)
      donor_nes <- donor_nes %>%
        dplyr::left_join(donor_meta, by = c("donor", "diagnosis"))
      n_after <- ncol(donor_nes)
      
      # Check if join succeeded
      if (n_after <= n_before) {
        if (verbose) {
          cat("  ERROR: Covariates were NOT added (join failed)\n")
          cat("  Checking join keys:\n")
          cat(sprintf("    donor_nes has donors: %s\n", 
                      paste(head(unique(donor_nes$donor), 3), collapse = ", ")))
          cat(sprintf("    donor_meta has donors: %s\n",
                      paste(head(unique(donor_meta$donor), 3), collapse = ", ")))
        }
        available_covs <- c()  # Clear so we don't try to use them
      } else {
        if (verbose) {
          cat("  Covariates added successfully:\n")
          for (cov in available_covs) {
            if (is.numeric(donor_nes[[cov]])) {
              n_missing <- sum(is.na(donor_nes[[cov]]))
              cat(sprintf("    %s (numeric): mean=%.2f, sd=%.2f, missing=%d\n",
                          cov, 
                          mean(donor_nes[[cov]], na.rm = TRUE),
                          sd(donor_nes[[cov]], na.rm = TRUE),
                          n_missing))
            } else {
              n_missing <- sum(is.na(donor_nes[[cov]]))
              n_levels <- length(unique(donor_nes[[cov]]))
              cat(sprintf("    %s (categorical): %d levels, missing=%d\n",
                          cov, n_levels, n_missing))
            }
          }
        }
      }
    }
    
    # Update covariates to only include successfully added ones
    covariates <- available_covs
  }
  
  # ============================================================================
  # Step 7: Statistical testing
  # ============================================================================
  
  if (verbose) cat("\n[Step 7] Statistical testing...\n")
  
  results <- list(
    donor_nes = donor_nes,
    summary_stats = NULL,
    test_wilcox = NULL,
    test_lm = NULL
  )
  
  # Summary statistics
  summary_stats <- donor_nes %>%
    dplyr::group_by(TF, diagnosis) %>%
    dplyr::summarise(
      n = n(),
      mean_NES = mean(NES, na.rm = TRUE),
      median_NES = median(NES, na.rm = TRUE),
      sd_NES = sd(NES, na.rm = TRUE),
      se_NES = sd_NES / sqrt(n),
      .groups = "drop"
    ) %>%
    tidyr::pivot_wider(
      names_from = diagnosis,
      values_from = c(n, mean_NES, median_NES, sd_NES, se_NES),
      names_glue = "{.value}_{diagnosis}"
    ) %>%
    dplyr::mutate(
      delta_median = median_NES_AD - median_NES_Ctrl,
      delta_mean = mean_NES_AD - mean_NES_Ctrl
    )
  
  results$summary_stats <- summary_stats
  
  write.csv(summary_stats,
            file.path(output_dir, "summary_statistics.csv"),
            row.names = FALSE)
  
  # Wilcoxon test
  if (test_type %in% c("wilcox", "both")) {
    
    if (verbose) cat("  Running Wilcoxon rank-sum tests...\n")
    
    test_wilcox <- lapply(top_tfs, function(tf) {
      
      tf_data <- donor_nes %>% dplyr::filter(TF == tf)
      
      ad_nes <- tf_data %>% dplyr::filter(diagnosis == "AD") %>% pull(NES)
      ctrl_nes <- tf_data %>% dplyr::filter(diagnosis == "Ctrl") %>% pull(NES)
      
      if (length(ad_nes) < 3 || length(ctrl_nes) < 3) {
        return(NULL)
      }
      
      test_result <- wilcox.test(ad_nes, ctrl_nes, alternative = "two.sided")
      
      # Effect size (Cohen's d)
      cohens_d <- (mean(ad_nes) - mean(ctrl_nes)) / 
        sqrt((var(ad_nes) + var(ctrl_nes)) / 2)
      
      data.frame(
        TF = tf,
        n_AD = length(ad_nes),
        n_Ctrl = length(ctrl_nes),
        median_AD = median(ad_nes),
        median_Ctrl = median(ctrl_nes),
        delta_median = median(ad_nes) - median(ctrl_nes),
        mean_AD = mean(ad_nes),
        mean_Ctrl = mean(ctrl_nes),
        delta_mean = mean(ad_nes) - mean(ctrl_nes),
        p_value = test_result$p.value,
        cohens_d = cohens_d,
        stringsAsFactors = FALSE
      )
      
    }) %>% dplyr::bind_rows()
    
    # FDR correction
    test_wilcox <- test_wilcox %>%
      dplyr::mutate(FDR = p.adjust(p_value, method = "BH")) %>%
      dplyr::arrange(p_value)
    
    results$test_wilcox <- test_wilcox
    
    write.csv(test_wilcox,
              file.path(output_dir, "wilcoxon_test_results.csv"),
              row.names = FALSE)
    
    if (verbose) {
      n_sig <- sum(test_wilcox$FDR < 0.05, na.rm = TRUE)
      cat(sprintf("    TFs tested: %d\n", nrow(test_wilcox)))
      cat(sprintf("    Significant (FDR < 0.05): %d\n", n_sig))
    }
  }
  
  # Linear model with covariates
  if (test_type %in% c("lm", "both") && 
      !is.null(covariates) && 
      length(covariates) > 0) {
    
    if (verbose) {
      cat("  Running linear models with covariates...\n")
      cat(sprintf("    Using covariates: %s\n", paste(covariates, collapse = ", ")))
    }
    
    test_lm <- lapply(top_tfs, function(tf) {
      
      tf_data <- donor_nes %>% dplyr::filter(TF == tf)
      
      if (nrow(tf_data) < 10) {
        return(NULL)
      }
      
      # Build formula
      formula_str <- sprintf("NES ~ diagnosis + %s", paste(covariates, collapse = " + "))
      
      tryCatch({
        model <- lm(as.formula(formula_str), data = tf_data)
        coef_summary <- summary(model)$coefficients
        
        # Extract diagnosis effect (comparing AD to Ctrl)
        diag_row <- grep("diagnosisAD", rownames(coef_summary))
        
        if (length(diag_row) == 0) {
          return(NULL)
        }
        
        data.frame(
          TF = tf,
          n = nrow(tf_data),
          beta_AD = coef_summary[diag_row, "Estimate"],
          se = coef_summary[diag_row, "Std. Error"],
          t_value = coef_summary[diag_row, "t value"],
          p_value = coef_summary[diag_row, "Pr(>|t|)"],
          r_squared = summary(model)$r.squared,
          adj_r_squared = summary(model)$adj.r.squared,
          stringsAsFactors = FALSE
        )
        
      }, error = function(e) {
        if (verbose) cat(sprintf("      WARNING: Model failed for %s\n", tf))
        return(NULL)
      })
      
    }) %>% dplyr::bind_rows()
    
    # Check if any models succeeded
    if (is.null(test_lm) || nrow(test_lm) == 0) {
      if (verbose) {
        cat("    WARNING: No linear models succeeded. Check covariates for missing data.\n")
      }
      test_lm <- NULL
    } else {
      # FDR correction
      test_lm <- test_lm %>%
        dplyr::mutate(FDR = p.adjust(p_value, method = "BH")) %>%
        dplyr::arrange(p_value)
    }
    
    results$test_lm <- test_lm
    
    if (!is.null(test_lm)) {
      write.csv(test_lm,
                file.path(output_dir, "linear_model_results.csv"),
                row.names = FALSE)
      
      if (verbose) {
        n_sig <- sum(test_lm$FDR < 0.05, na.rm = TRUE)
        cat(sprintf("    TFs tested: %d\n", nrow(test_lm)))
        cat(sprintf("    Significant (FDR < 0.05): %d\n", n_sig))
      }
    }
  }
  
  # ============================================================================
  # Step 8: Create validation summary
  # ============================================================================
  
  if (verbose) cat("\n[Step 8] Creating validation summary...\n")
  
  # Combine test results
  if (!is.null(results$test_wilcox)) {
    
    validation_summary <- results$test_wilcox %>%
      dplyr::select(TF, n_AD, n_Ctrl, delta_median, delta_mean,
                    p_value_wilcox = p_value, FDR_wilcox = FDR, cohens_d)
    
    if (!is.null(results$test_lm)) {
      validation_summary <- validation_summary %>%
        dplyr::left_join(
          results$test_lm %>% 
            dplyr::select(TF, beta_AD, p_value_lm = p_value, FDR_lm = FDR),
          by = "TF"
        )
    }
    
    # Add validation status
    validation_summary <- validation_summary %>%
      dplyr::mutate(
        validated_wilcox = FDR_wilcox < 0.05,
        suggestive_wilcox = p_value_wilcox < 0.05 & FDR_wilcox >= 0.05,
        validated = validated_wilcox
      )
    
    if (!is.null(results$test_lm)) {
      validation_summary <- validation_summary %>%
        dplyr::mutate(
          validated_lm = FDR_lm < 0.05,
          validated = validated_wilcox | validated_lm
        )
    }
    
    write.csv(validation_summary,
              file.path(output_dir, "validation_summary.csv"),
              row.names = FALSE)
    
    results$validation_summary <- validation_summary
    
    if (verbose) {
      cat("\n")
      cat("  Validation Summary:\n")
      cat(sprintf("    Total TFs tested: %d\n", nrow(validation_summary)))
      cat(sprintf("    Validated (FDR < 0.05): %d\n", 
                  sum(validation_summary$validated, na.rm = TRUE)))
      cat(sprintf("    Suggestive (p < 0.05, FDR >= 0.05): %d\n",
                  sum(validation_summary$suggestive_wilcox, na.rm = TRUE)))
      cat(sprintf("    Not replicated: %d\n",
                  sum(!validation_summary$validated, na.rm = TRUE)))
    }
  }
  
  # ============================================================================
  # Done
  # ============================================================================
  
  if (verbose) {
    cat("\n")
    cat(strrep("=", 80), "\n")
    cat("VALIDATION COMPLETE\n")
    cat(strrep("=", 80), "\n")
    cat(sprintf("\nResults saved to: %s\n", output_dir))
  }
  
  return(results)
}

################################################################################
# Example Usage
################################################################################

# # Load data
mssm <- readRDS("Fullard_2025_MSSM_labelled.RDS")

# Define Top TFs from meta-analysis
top_tfs <- read.csv("D:/Senior Thesis Results/Cross Dataset Analysis/Top TF.csv")$TF
# 
# # Run validation
results <- run_mssm_validation(
  seurat_obj = mssm,
  top_tfs = top_tfs,
  diagnosis_col = "disease",
  donor_col = "sample_id",
  predicted_id_col = "predicted.id",
  prediction_score_col = "prediction.score.max",
  score_threshold = 0.6,
  min_cells = 10,
  covariates = c("Age", "Sex", "genetic_ancestry"),
  test_type = "both",
  output_dir = "MSSM_Validation",
  verbose = TRUE
)

# View validation summary
View(results$validation_summary)

# View Wilcoxon results
View(results$test_wilcox)

# View linear model results (with covariates)
View(results$test_lm)
