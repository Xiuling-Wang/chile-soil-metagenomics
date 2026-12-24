# From the repository root: Rscript --vanilla study_inputs/KO_models.R KO_results
# Inputs are the archived subset-specific offsets and fixed fractional KO counts.
suppressPackageStartupMessages(library(edgeR))
if (as.character(packageVersion("edgeR"))!="4.6.3" || as.character(packageVersion("limma"))!="3.64.3")
  stop("Use the study versions edgeR 4.6.3 and limma 3.64.3 (R 4.5.1).")
set.seed(42)
message(R.version.string, ", edgeR ",packageVersion("edgeR"), ", limma ",packageVersion("limma"))
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L)
dir.create(args[1],recursive=TRUE,showWarnings=FALSE)
base <- file.path("study_inputs","counts")
tab <- function(n) read.delim(file.path(base,n),check.names=FALSE,stringsAsFactors=FALSE)
source("study_inputs/sample_key.R")
samples <- read_sample_key()
counts <- readRDS(file.path(base,"KO_counts_15.rds"))
off <- tab("TMM_offsets.tsv")
membership <- tab("KO_filter_membership.tsv.gz")
stopifnot(identical(names(counts)[-1],samples$sample_id),nrow(counts)==9031L,
          !anyDuplicated(counts$KO),!any(samples$sample_id %in% c("C03","C18")))
n <- c(A_surface=6934L,AB_depth=7704L,AB_complete_depth=7500L)
for (key in names(n)) {
  dm <- tab(paste0("KO_design_",key,".tsv"))
  id <- dm$sample_id
  key_rows <- samples[match(id,samples$sample_id),]
  stopifnot(!anyNA(key_rows))
  if (key == "A_surface") {
    stopifnot(all(dm$groupNB == (key_rows$site == "NA")), all(dm$groupLC == (key_rows$site == "LC")))
  } else {
    stopifnot(all(key_rows$site == "NA"))
    for (pit in intersect(c("pitNB2","pitNB3"),names(dm)))
      stopifnot(all(dm[[pit]] == (key_rows$pit == sub("^pitNB","NA",pit))))
  }
  design <- as.matrix(dm[,-1,drop=FALSE])
  rownames(design) <- id
  coeff <- grep("^group",colnames(design))
  nt <- off[off$analysis==key,]
  nt <- nt[match(id,nt$sample_id),]
  stopifnot(identical(nt$sample_id,id),length(coeff)==2L,qr(design)$rank==ncol(design))
  mat <- as.matrix(as.data.frame(counts)[,id,drop=FALSE])
  rownames(mat) <- counts$KO
  y <- DGEList(counts=mat,lib.size=nt$full_catalog_library_size)
  y$samples$norm.factors <- nt$norm_factor
  keep <- filterByExpr(y,design=design,min.count=10)
  control <- membership[membership$analysis==key,]
  stopifnot(sum(keep)==n[key],all(keep==control$retained[match(counts$KO,control$KO)]))
  y <- y[keep,,keep.lib.sizes=TRUE]
  stopifnot(max(abs(as.numeric(getOffset(y))-log(nt$effective_library_size)))<1e-10)
  y <- estimateDisp(y,design,robust=TRUE)
  fit <- glmQLFit(y,design,robust=TRUE)
  export <- function(test,contrast) {
    t <- test$table
    result <- data.frame(KO=rownames(t),t,FDR=p.adjust(t$PValue,"BH"),check.names=FALSE)
    write.table(result,file.path(args[1],paste0(key,"_",contrast,".tsv")),
                sep="\t",row.names=FALSE,quote=FALSE)
    message(key," ",contrast," tested ",nrow(t),", BH < 0.05 ",sum(result$FDR<0.05))
  }
  export(glmQLFTest(fit,coef=coeff),"omnibus")
  lev <- if(key=="A_surface")c("SG","LC","NA") else c("5_10","20_40","60_80")
  for(pair in combn(1:3,2,simplify=FALSE)) {
    v <- numeric(ncol(design))
    if(pair[1]>1)v[coeff[pair[1]-1]] <- -1
    v[coeff[pair[2]-1]] <- 1
    export(glmQLFTest(fit,contrast=v),paste0(lev[pair[2]],"_vs_",lev[pair[1]]))
  }
}
