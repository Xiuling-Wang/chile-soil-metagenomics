# Community KO abundances at Nahuelbuta. Run after KO_models.R and validation.R.
suppressPackageStartupMessages(library(readxl))
source("study_inputs/sample_key.R")
tab <- function(f) read.delim(f, check.names=FALSE, na.strings="", stringsAsFactors=FALSE)
key <- subset(read_sample_key(), site=="NA")
key <- key[order(key$pit, as.numeric(sub("-.*","",key$depth_cm))),]
id <- key$sample_id
ko <- c("K01113","K09474","K22390")
depth <- unique(key$depth_cm)
stopifnot(identical(depth,c("5-10","20-40","60-80")))
m <- as.data.frame(readRDS("study_inputs/counts/KO_counts_15.rds"))
lib <- subset(tab("study_inputs/counts/TMM_offsets.tsv"),analysis=="AB_depth")
lib <- lib[match(id,lib$sample_id),]
stopifnot(identical(lib$sample_id,id),!anyDuplicated(m$KO),all(ko %in% m$KO),
          all(lib$effective_library_size>0))
x <- t(as.matrix(m[match(ko,m$KO),id]))
cpm <- sweep(x,1,lib$effective_library_size,"/")*1e6
colnames(cpm) <- ko
# Use observed values only. NA2 has no measured total C, and C11 lacks a pH measurement.
soil <- read_excel("supplements/Tables_S1-S4.xlsx",sheet="Table S1A",range="A3:M18")
soil <- soil[match(id,soil$Sample),]
stopifnot(identical(soil$Sample,id),all(soil$Site=="NA"),all(paste0("NA",soil[[3]])==key$pit),
          identical(soil[[4]],key$depth_cm),all(is.na(soil$pH)==(id=="C11")),
          all(is.na(soil[[13]])==(key$pit=="NA2")))
soc <- tab("study_inputs/audit/SOC_NA.tsv")
layer <- paste0(sub("^NA","Nb_",key$pit),"_",key$depth_cm)
soc <- soc[match(layer,soc$layer),]
stopifnot(identical(soc$layer,layer),all(abs(soil[[5]]-soc$latitude)<1e-7),
          all(abs(soil[[6]]-soc$longitude)<1e-7),all(is.finite(soc$organic_C_pct)))
full <- data.frame(sample=id,pit=key$pit,depth_cm=key$depth_cm,pH=soil$pH,
                   TC_pct=soil[[13]],SOC_pct_external=soc$organic_C_pct,cpm)
# Five subsoil contrasts share three reference topsoils. These differences are descriptive.
subsoil <- which(key$depth_cm!="5-10")
top <- which(key$depth_cm=="5-10")
ref <- top[match(key$pit[subsoil],key$pit[top])]
stopifnot(length(ref)==5,all(key$pit[ref]==key$pit[subsoil]))
delta <- data.frame(subsoil=id[subsoil],topsoil=id[ref],pit=key$pit[subsoil],
                    depth_cm=key$depth_cm[subsoil],cpm[subsoil,]-cpm[ref,])
results <- function(model,n) {
  a <- tab(paste0("KO_results/",model,"_omnibus.tsv"))
  b <- tab(paste0("validation/mult_",model,".tsv"))
  stopifnot(nrow(a)==n,nrow(b)==n,!anyDuplicated(a$KO),!anyDuplicated(b$KO),
            setequal(a$KO,b$KO),all(ko %in% a$KO),
            max(abs(a$FDR-p.adjust(a$PValue,"BH")))<1e-9,
            max(abs(b$q-p.adjust(b$PValue,"BH")))<1e-9)
  data.frame(full=a$FDR[match(ko,a$KO)],KOref=b$q[match(ko,b$KO)])
}
mu <- sapply(depth,function(d) colMeans(cpm[key$depth_cm==d,,drop=FALSE]))
tests <- data.frame(KO=ko,annotation=c("phoD","phoN","type 7"),mu,
                    results("AB_depth",7704L),results("AB_complete_depth",7500L),check.names=FALSE)
names(tests)[6:9] <- c("BH_full_8","BH_KO_8","BH_full_6","BH_KO_6")
tables <- list(Phosphatases_samples=full,Phosphatases_paired=delta,Phosphatases_tests=tests)
for (name in names(tables))
  write.table(tables[[name]],paste0("validation/",name,".tsv"),sep="\t",na="",row.names=FALSE,quote=FALSE)
if ("--check-book" %in% commandArgs(trailingOnly=TRUE)) {
  f <- "supplements/Supplementary_Data_S1.xlsx"
  for (i in seq_along(tables)) {
    a <- tables[[i]]
    b <- read_excel(f, sheet="Phosphatases_NA", range=c("A5:I12","A22:G26","A16:I18")[i],col_names=FALSE,.name_repair="minimal")
    stopifnot(identical(dim(a),dim(b)))
    for(j in seq_along(a)){
      x <- a[[j]]
      y <- b[[j]]
      stopifnot(identical(is.na(x),is.na(y)))
      if (is.numeric(x)) stopifnot(max(abs(x-y),na.rm=TRUE)<1e-8) else stopifnot(identical(x,y))
    }
  }
  message("All three phosphatase tables match Supplementary Data S1.")
}
print(tests)
