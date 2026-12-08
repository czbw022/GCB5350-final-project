setwd("~/P00_Final_Project_Data")
list.files()
file.info("microglia_combined.rds")$size

############################ Section 1: single cell RNA-seq analysis ########################### 
# Step 0: Import data into R environment and initiating libraries

library(Matrix)
library(dplyr)
library(ggplot2)
library(Seurat)
set.seed(925)

obj <- readRDS("microglia_combined.rds")
genes <- obj$genes
head(genes)
head(obj$counts)
head(obj$cells)
metadata <- obj$cells
rownames(metadata) <- metadata$barcodekey
obj$meta.data <- metadata

# Step 1: Quality control
genes <- obj$genes
table(startsWith(genes$symbol, "MT-"))

rm(obj, metadata)
gc()

# This line repeatedly crashes in Cocalc, so instead we will read in a locally prepared RDS that was uploaded to cocalc instead
#sc <- CreateSeuratObject(counts = obj$counts, meta.data = obj$meta.data) 

sc <- readRDS("pre_QC_intermediate.RDS")

colnames(sc@meta.data)

mt_genes <- genes$ensembl[!is.na(genes$symbol) & startsWith(genes$symbol, "MT-")]
sc <- PercentageFeatureSet(sc, features = mt_genes, col.name = "percent.mito")
summary(sc$percent.mito)

#VlnPlot(sc, features = c("nCount_RNA", "nFeature_RNA", "percent.mito"), group.by = "AD_status", layer = "counts")
# Violin plot takes too long to load so I went for a histogram
hist(sc$percent.mito)
hist(sc$nCount_RNA)
hist(sc$nFeature_RNA)

sc <- subset(sc, nFeature_RNA > 250 & nCount_RNA > 500 & percent.mito < 5)
dim(sc[[]])


# Step 2: Determine diagnosis labels for downstream differential expression
head(unique(sc$donor_id),20)
table(sc$development_stage)
table(sc$disease, sc$AD_status)
sc$age <- as.numeric(substring(sc$development_stage, 1,2))
table(sc$disease)

# Determine donor-level eligibility                    
donors <- sc[[]] %>%
  group_by(donor_id, age, sex, AD_status, disease) %>%
  summarize(n_cells = n(), .groups="drop") %>%
  mutate(diagnosis = if_else(
    disease == "normal", "Control", "AD"
  ), 
  eligible = age >= 60 & n_cells >= 50)

table(donors[donors$eligible == TRUE,]$disease) # 446 eligible AD donors, 279 AD, 167 normal

# Step 3: Pseudobulking single-cell data into donor-level aggregates
pseudobulk <- AggregateExpression(sc, assays= "RNA", group.by = "donor_id", verbose=FALSE)$RNA
# Running this function automatically replaced underscores with dashes, was not part of the design!
rm(sc)
gc()

rownames(pseudobulk)[1:10] # gene x donor pseudobulk table

donors <- as.data.frame(filter(donors, eligible))

table(colnames(pseudobulk) %in% donors$donor_id) # because of the change made by AggregateExpression the names don't match anymore
colnames(pseudobulk) <- gsub("-","_", colnames(pseudobulk))
pseudobulk <- pseudobulk[,donors$donor_id, drop=FALSE]
stopifnot(identical(colnames(pseudobulk), donors$donor_id))
rownames(donors) <- donors$donor_id

# pb <- CreateSeuratObject(counts = pseudobulk, meta.data = donors)
#saveRDS(pb, "microglia_pseudobulk.rds")
pb <- readRDS("microglia_pseudobulk.rds")

# Step 4: Donor-level normalization and then differential expression
library(edgeR)
pb@meta.data <- pb@meta.data %>% mutate(
  diagnosis = factor(diagnosis, levels = c("Control", "AD")),
  sex = factor(sex)
)

design <- model.matrix(~diagnosis + age + sex, data = pb@meta.data)
y <- DGEList(counts = pseudobulk)
keep <- filterByExpr(y, design = design, min.count = 10, min.total.count = 15)

y <- y[keep, , keep.lib.sizes= FALSE]
y <- calcNormFactors(y, method = "TMM")
y <- estimateDisp(y, design, robust=TRUE)

fit <- glmQLFit(y, design, robust= TRUE)
test <- glmQLFTest(fit, coef = "diagnosisAD")
de <- topTags(test, n = Inf, sort.by = "none")$table
de$ensembl <- rownames(de)

de <- left_join(genes, de, by = "ensembl")
head(de)

write.csv(de, "MSSM Microglia DE Results.csv", row.names=FALSE)

ggplot(de, aes(logFC, -log10(PValue), color = (FDR < 0.05))) + geom_point() +
  theme_classic() + labs(x = "AD versus Control log2FC", y = "-log10(p.value)", title = "Volcano plot")
# the shape & color of the volcano plot makes sense, proceed!

# Step 5: Reading in the published plasma AD effects
# GNPC plasma proteomic effects of these genes are derived fromo SuppTbl5 from Imam et al. 2025
# "The Global Neurodegeneration Proteomics Consortium: biomarker and drug target discovery for common neurodegenerative diseases and aging"

library(readxl)
protein_raw <- read_excel("41591_2025_3834_MOESM3_ESM.xlsx", sheet = "SuppTbl5",
                          skip = 1, na = c("", "NA", "None"))
# for some reason some NA values are written as "None", so didn't want that to confuse later code

head(protein_raw)
colnames(protein_raw)
# for context, GNPC is composed of a bunch of smaller cohorts, each named with a letter

protein <- protein_raw %>% transmute(
  assay = as.character(SeqId),
  gene = trimws(EntrezGeneSymbol),
  uniprot = UniProt,
  plasma_beta = Avg_StdBeta_weighted_AD,
  plasma_p = Meta_p_weighted_AD, 
  plasma_FDR = Meta_pval_FDR_AD) %>%
  add_count(gene, name = "n_assays")

head(protein)
table(protein$n_assays)
protein = protein %>% filter(n_assays == 1 & is.finite(plasma_beta)) 
# for context, somascan assays often have a many to one relationship with proteins

write.csv(protein, "GNPC Plasma Protein Effects.csv")

# Step 6: Matching the RNA and protein identities
de$symbol <- trimws(de$symbol)
table(protein$gene %in% de$symbol)

gene_merged <- inner_join(de, protein, by = c("symbol" = "gene")) %>% 
  filter(is.finite(logFC)) %>%
  arrange(desc(logFC))

head(gene_merged)

write.csv(gene_merged, "Plasma-Brain Differential Merged.csv")

# Step 6: Calculate the brain-blood correspondence
correlation <- cor.test(gene_merged$logFC, gene_merged$plasma_beta, method = "spearman")

gene_deg <- gene_merged %>% filter(FDR < 0.05)
gene_dep <- gene_merged %>% filter(plasma_FDR < 0.05)
gene_de <- gene_merged %>% filter(FDR < 0.05 & plasma_FDR < 0.05)

correlation_deg <- cor.test(gene_deg$logFC, gene_deg$plasma_beta, method = "spearman")
correlation_dep <- cor.test(gene_dep$logFC, gene_dep$plasma_beta, method = "spearman")
correlation_de <- cor.test(gene_de$logFC, gene_de$plasma_beta, method = "spearman")

print(correlation)
print(correlation_deg)
print(correlation_dep)
print(correlation_de)

plot <- ggplot(gene_merged, aes(x = logFC, y = plasma_beta)) +
  geom_point(color = "darkblue", alpha = 0.5) +
  geom_smooth(method = "lm", formula = y ~ x,
              se = FALSE, color = "firebrick") +
  annotate(
    "text", x = -Inf, y = Inf,
    hjust = -0.1, vjust = 1.5,
    label = sprintf("Spearman rho = %.3f", unname(correlation$estimate))
  ) +
  theme_classic() +
  labs(
    x = "Microglial AD vs control RNA log2FC",
    y = "Plasma AD vs control effect (standardized beta)"
  )

ggsave("RNA_plasma_correspondence.png", plot, width = 6, height = 5, dpi=300)

# so the story of the day is that across all genes with finite RNA effects, they do not have strong
# correlation with the plasma effects with regards to AD diagnosis. This is in fact the 
# motivating question behind my own research! It's that can we find smaller subsets of proteins
# that retain strong brain-blood correlation, and trying to understand why
