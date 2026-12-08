# Run locally; does not perform the student's QC, normalization or DE analysis.
args <- commandArgs(trailingOnly=TRUE)
root <- if(length(args)) args[1] else '.'
source_dir <- if(length(args)>1) args[2] else file.path(root,'downloaded_public')
suppressPackageStartupMessages(library(Matrix))
dir.create(file.path(root,'.'),recursive=TRUE,showWarnings=FALSE)
dir.create(file.path(root,'provenance'),recursive=TRUE,showWarnings=FALSE)
message('Reading original all-gene count export (no symbol filtering).')
cache<-file.path(root,'preparation/cache')
if(file.exists(file.path(cache,'COMPLETE.txt'))){
 dims<-scan(file.path(cache,'dimensions.txt'),quiet=TRUE)
 readbin<-function(n,what,size,N){con<-file(file.path(cache,n),'rb');on.exit(close(con));readBin(con,what,n=N,size=size,endian='little')}
 x<-new('dgCMatrix',Dim=as.integer(dims[1:2]),
        p=readbin('indptr.bin','integer',4,dims[2]+1),
        i=readbin('indices.bin','integer',4,dims[3]),
        x=readbin('values.bin','double',8,dims[3]))
 validObject(x)
} else x <- as(readMM(file.path(source_dir,'matrix.mtx')),'CsparseMatrix')
cells <- read.csv(file.path(source_dir,'metadata.csv'),check.names=FALSE)
bars <- read.delim(file.path(source_dir,'barcodes.tsv'),header=FALSE)$V1
ids <- read.delim(file.path(source_dir,'features.tsv'),header=FALSE)$V1
stopifnot(nrow(x)==length(ids),ncol(x)==length(bars),identical(bars,cells$barcodekey),
          !anyDuplicated(ids),!anyDuplicated(bars),all(cells$cell_type=='microglial cell'))
rownames(x)<-ids;colnames(x)<-bars
stopifnot(all(x@x>=0),all(x@x==floor(x@x)))
recomputed<-colSums(x)
count_disagreement<-sum(recomputed!=cells$n_counts)
write.csv(data.frame(cell_id=bars,exported_matrix_total=recomputed,source_metadata_n_counts=cells$n_counts),
          file.path(root,'provenance/count_total_audit.csv'),row.names=FALSE)
genes <- read.csv(file.path(root,'gene_annotation.csv'),check.names=FALSE)
genes <- genes[match(ids,genes$ensembl),,drop=FALSE]
stopifnot(identical(ids,genes$ensembl))
obj <- list(counts=x,cells=cells,genes=genes,
 provenance=list(dataset_id='37a17b78-4864-4a42-b67b-31c00962795a',
   source='Existing MSSM MatrixMarket export used by GNPC; strict AD/normal microglia only',
   counts='Unnormalized nonnegative integer counts; public source already preprocessed by authors',
   class_preparation='Format conversion only; no additional cell/gene QC, donor exclusions, normalization or DE',
   original_scope='112785 microglia, 585 donors, 34176 original Ensembl features'))
message('Writing full portable RDS.')
saveRDS(obj,file.path(root,'MSSM_microglia_counts.rds'),compress='gzip',version=3)
# The chunked copy lets a small-RAM CoCalc instance do QC and pseudobulk without
# materializing the entire matrix. Each donor occurs in one chunk only.
donors <- sort(unique(cells$donor_id)); groups<-split(donors,ceiling(seq_along(donors)/20))
index<-list()
for(i in seq_along(groups)){
 j<-which(cells$donor_id %in% groups[[i]])
 name<-sprintf('microglia_%03d.rds',i)
 saveRDS(list(counts=x[,j,drop=FALSE],cells=cells[j,,drop=FALSE]),
         file.path(root,'.',name),compress='gzip',version=3)
 index[[i]]<-data.frame(file=name,n_cells=length(j),n_donors=length(groups[[i]]))
 message('Chunk ',i,'/',length(groups))
}
write.csv(do.call(rbind,index),file.path(root,'chunk_index.csv'),row.names=FALSE)
write.csv(cells,file.path(root,'cell_metadata.csv'),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(root,'provenance/local_R_session.txt'))
writeLines(c(paste('genes',nrow(x)),paste('cells',ncol(x)),paste('donors',length(donors)),
             paste('Source metadata count disagreements',count_disagreement),
             'QC must use recomputed matrix totals, not pre-existing metadata totals.'),file.path(root,'provenance/RNA_PREPARATION_VALIDATION.txt'))
message('RNA PREPARATION COMPLETE')
