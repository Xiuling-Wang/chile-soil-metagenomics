# Run at the repository root after KO_models.R and soil_analysis/run.R.
# All sensitivity checks are secondary. Original results are read, never overwritten.
dir.create("validation",showWarnings=FALSE)
stopifnot(file.exists("soil_results/soil_PCA_inputs.tsv"),file.exists("KO_results/AB_depth_omnibus.tsv"),
          as.character(packageVersion('edgeR'))=='4.6.3',as.character(packageVersion('limma'))=='3.64.3',
          packageVersion('vegan')=='2.7-2')
library(data.table); library(vegan); library(permute);library(edgeR)
setDTthreads(2)
readc=function(file,head=TRUE) fread(cmd=paste("gzip -cd study_inputs/counts/",file,".tsv.gz",sep=""),header=head,na.strings="")
k=readRDS("study_inputs/counts/KO_counts_15.rds")
source("study_inputs/sample_key.R")
meta=read_sample_key()
g=readc("gene_counts");leng=readc("gene_lengths",FALSE);ann=readc('gene_to_KO')
id=meta$sample_id;stopifnot(identical(names(g)[-1],id),!anyDuplicated(g$GeneName),!anyDuplicated(leng[[1]]))
idx=match(ann$GeneName,g$GeneName);l=leng[[2]][match(g$GeneName,leng[[1]])]
stopifnot(!anyNA(l),!anyNA(idx),all(l>0))
cat("genes ",nrow(g),"annotated rows ",nrow(ann),"\n")
kt=matrix(0,nrow(k),15,dimnames=list(k$KO,id));err=0
for (j in id) {
 raw=g[[j]][idx]/ann$n_valid_KO
 z=rowsum(cbind(raw,raw/l[idx]),ann$KO,reorder=FALSE)
 kt[,j]=z[k$KO,2];err=max(err,max(abs(z[k$KO,1]-k[[j]])))
}
cat("KO raw max dif",err,"\n")
rm(leng,ann,idx,raw,z);invisible(gc())
hbray=function(x)as.matrix(vegdist(decostand(t(x),"hellinger"),"bray"))
mc=readc("mag_counts");mg=fread("study_inputs/genomes/index.tsv")
stopifnot(nrow(mc)==228L,!anyDuplicated(mc$Sample),setequal(mc$Sample,mg$MAG))
mt=as.matrix(mc[,..id])/mg$length_bp[match(mc$Sample,mg$MAG)]
rownames(mt)=mc$Sample
dists=list(gene=as.matrix(read.delim('soil_analysis/inputs/gene_Hellinger_Bray_15.tsv',row.names=1)),KO=hbray(kt),MAG=hbray(mt))
stopifnot(max(abs(dists$KO-as.matrix(read.delim('soil_analysis/inputs/KO_Hellinger_Bray_15.tsv',row.names=1))))<1e-8)
stopifnot(identical(id,sprintf("C%02d",c(1,4:17))), sum(meta$site=="NA")==8L,
          all(is.finite(mt)),err < 1e-9)
sets=list(surface=2:10,depth=8:15,complete=c(8,9,11,12,14,15))
fit=function(d,ii,key,mod=FALSE) {
 group=factor(if(key=='surface') meta$site[ii] else meta$depth_cm[ii])
 pm=if(key=='surface')999L else as.matrix(allPerms(length(ii),control=how(blocks=factor(meta$pit[ii]))))
 set.seed(42);a=adonis2(d~group,permutations=pm)
 dp=c(NA,NA)
 if(key!='complete'){
  b=if(mod)betadisper(d,group,type='median',add='lingoes')else betadisper(d,group,type='median',bias.adjust=TRUE)
  set.seed(42);c=permutest(b,permutations=pm);dp=unlist(c$tab[1,c("F","Pr(>F)")])
 }
 data.frame(R2=a$R2[1],F=a$F[1],p=a$'Pr(>F)'[1],dF=dp[1],dp=dp[2],row.names=NULL)
}
ans=list()
for (method in c('HB','rCLR'))for (key in names(sets))for(m in if(method=='HB')names(dists) else c('KO','MAG')){
 ii=sets[[key]]
 if (method=='HB')d=as.dist(dists[[m]][ii,ii])else {
  x=t((if(m=='KO') kt else mt)[,ii]);x=x[,colSums(x)>0];set.seed(42)
  d=dist(decostand(x,'rclr',impute=TRUE,ropt=3))
 }
 ans[[length(ans)+1]]=cbind(data.frame(method,key,m),fit(d,ii,key))
}
df=as.data.table(do.call(rbind,ans))
df[,c("BH","dBH"):=list(p.adjust(p,"BH"),p.adjust(dp,"BH")),by=.(method,key)]
fwrite(df,'validation/S3A.tsv',sep='\t');print(df)
mods=readc("curated_feature_sample_TPM")[tier=="primary"]
ans=list()
for(variant in unique(mods$analysis_variant))for(mod in unique(mods$module))for(key in c('surface','depth')){
 ii=sets[[key]]
 z=mods[analysis_variant==variant & module==mod]
 # Preserve the archived category order independently of display names and locale.
 # Reordering rows can shift the last digits of the spatial median in PERMDISP.
 if (variant == "sensitivity_category_fractional" && mod == "pedogenic_resource_acquisition") {
   features <- c("Catecholate siderophore synthesis", "EPS and aggregation",
                 "PQQ biosynthesis genes and gcd", "P acquisition")
   stopifnot(setequal(z$marker, features))
   z[, marker := factor(marker, levels = features)]
 }
 mm=xtabs(TPM~marker+sample_id,z);x=as.matrix(mm[,id[ii]]);d=as.dist(hbray(x))
 ans[[length(ans)+1]]=cbind(data.frame(variant,mod,key),fit(d,ii,key,TRUE))
}
df=as.data.table(do.call(rbind,ans));df[,c("BH","dBH"):=list(p.adjust(p,"BH"),p.adjust(dp,"BH")),by=variant]
fwrite(df,'validation/S2B.tsv',sep='\t')
off=fread("study_inputs/counts/TMM_offsets.tsv")
for (m in unique(off$analysis)){
 h=off[analysis==m];ss=h$sample_id;g0=as.matrix(g[,..ss])
 stopifnot(max(abs(calcNormFactors(g0)-h$norm_factor)) < 1e-8, all(colSums(g0)==h$full_catalog_library_size))
 cat(m,'TMM max abs err',max(abs(calcNormFactors(g0)-h$norm_factor)),'library err',max(abs(colSums(g0)-h$full_catalog_library_size)),"\n")
 rm(g0);invisible(gc())
}
x=as.matrix(g[,..id]);invisible(gc())
stopifnot(max(abs(hbray(x/l)-dists$gene)) < 1e-8)
rm(x); invisible(gc())
# Check archived S2B and S3A rows independently of the newly fitted models.
for(tag in c("S2B","S3A")){
  now=fread(paste0("validation/",tag,".tsv"))
  target=fread(paste0("study_inputs/audit/",tag,"_reference.tsv"))
  stopifnot(identical(dim(now),dim(target)),identical(names(now),names(target)))
  for(v in names(now))stopifnot(isTRUE(all.equal(now[[v]],target[[v]],tolerance=1e-7,check.attributes=FALSE)))
  message("Rebuilt ",tag," (",nrow(now)," rows)")
}
rm(kt,mt);invisible(gc())

# KO-relative TMM using the same filtering families as the primary analysis
library(edgeR)
base="study_inputs/counts/";tab=function(n)read.delim(paste0(base,n),check.names=FALSE,na.strings="")
counts=readRDS(paste0(base,"KO_counts_15.rds"))
offset=tab("TMM_offsets.tsv")
checks=list()
for(key in c("AB_depth","AB_complete_depth","A_surface")){
 dm=tab(paste0("KO_design_",key,".tsv"));id=dm$sample_id;des=as.matrix(dm[,-1])
 m=as.matrix(as.data.frame(counts)[,id,drop=FALSE]);rownames(m)=counts$KO
 ref=read.delim(paste0("KO_results/",key,"_omnibus.tsv"))
 s=ref$KO[ref$FDR<.05];nt=offset[offset$analysis==key,];nt=nt[match(id,nt$sample_id),]
 cat(key,"KO-assigned fraction",paste(id,round(colSums(m)/nt$full_catalog_library_size,3),collapse=" "),"\n")
 for (mode in c("control","KOref")){
  y=DGEList(m,lib.size=nt$full_catalog_library_size)
  if(mode=="control")y$samples$norm.factors=nt$norm_factor
  if(mode=="KOref")y=calcNormFactors(DGEList(m),method="TMM")
  keep=rownames(m)%in%ref$KO
  y=y[keep,,keep.lib.sizes=TRUE]
  set.seed(42)
  y=estimateDisp(y,des,robust=TRUE);fit=glmQLFit(y,des,robust=TRUE)
  f=glmQLFTest(fit,coef=grep("^group",colnames(des)))$table
  q=p.adjust(f$PValue,"BH");v=rownames(f)[q<.05]
  if(mode=="control")stopifnot(max(abs(ref$FDR[match(rownames(f),ref$KO)]-q))<1e-9)
  if(mode=="KOref")write.table(data.frame(KO=rownames(f),f,q=q),paste0('validation/mult_',key,'.tsv'),quote=FALSE,row.names=FALSE,sep='\t')
  checks[[paste(key,mode)]]=data.frame(model=key,reference=mode,tested=nrow(f),significant=length(v),shared=length(intersect(v,s)),min_FDR=min(q))
  cat(mode,nrow(f),"sig",length(v),"overlap",length(intersect(v,s)),"minimum",min(q),"\n")
 }
}
fwrite(rbindlist(checks),"validation/normalization.tsv",sep="\t")

# Omit one NA library at a time, refitting full-catalogue TMM and filtering
library(edgeR); library(data.table);setDTthreads(2)
stopifnot(as.character(packageVersion('edgeR'))=='4.6.3',as.character(packageVersion('limma'))=='3.64.3')
source_dir="study_inputs/counts/"
k=readRDS(paste0(source_dir,"KO_counts_15.rds"))

dm=read.delim(paste0(source_dir,"KO_design_AB_depth.tsv"),check.names=FALSE)
ref=read.delim("KO_results/AB_depth_omnibus.tsv")
r=ref$KO[ref$FDR<0.05]
ans=list();influence=list()
for(exclude in c("none",dm$sample_id)){
 d=dm[dm$sample_id!=exclude,]
 des=as.matrix(d[,-1]);id=d$sample_id
 stopifnot(qr(des)$rank==ncol(des))
 m=as.matrix(as.data.frame(k)[,id,drop=FALSE]);rownames(m)=k$KO
 genes=as.matrix(g[,..id])
 y=DGEList(m,lib.size=colSums(genes),norm.factors=calcNormFactors(genes))
 rm(genes);invisible(gc())
 keep=filterByExpr(y,design=des,min.count=10)
 y=y[keep,,keep.lib.sizes=TRUE]
 set.seed(42);y=estimateDisp(y,des,robust=TRUE);fit=glmQLFit(y,des,robust=TRUE)
 f=glmQLFTest(fit,coef=grep("^group",colnames(des)))$table
 f$FDR=p.adjust(f$PValue,"BH");v=rownames(f)[f$FDR<.05]
 if(exclude=='none')stopifnot(max(abs(ref$FDR[match(rownames(f),ref$KO)]-f$FDR))<1e-9)
 cat(exclude,nrow(f),length(v),length(intersect(v,r)),round(y$common.dispersion,4),round(f[c("K02361","K01991","K01113"),"FDR"],5),"\n")
 influence[[exclude]]=data.frame(omit=exclude,tested=nrow(f),significant=length(v),overlap=length(intersect(v,r)),dispersion=y$common.dispersion)
 ans[[exclude]]=data.frame(omit=exclude,KO=rownames(f),f)
}
fwrite(rbindlist(ans),"validation/influence.tsv",sep="\t")

fwrite(rbindlist(influence),"validation/leave_one.tsv",sep="\t")

# Repeat the continuous soil models under alternative observation masks
models=list()
M=read.delim("soil_results/soil_PCA_inputs.tsv",row.names=1)
Mats=lapply(c("gene","KO"),function(z)as.matrix(read.delim(paste0('soil_analysis/inputs/',z,'_Hellinger_Bray_15.tsv'),row.names=1)))
for(test in c('C11-removed-PCA14','all-observed-PCA12','also-no-AZ-PCA11','also-no-AZ-PCA14','complete-surface-only')){
 select=switch(test,'C11-removed-PCA14'=setdiff(1:15,9),'all-observed-PCA12'=setdiff(1:15,c(9,12,15)),'also-no-AZ-PCA11'=setdiff(2:15,c(9,12,15)),'also-no-AZ-PCA14'=setdiff(1:15,1),'complete-surface-only'=setdiff(1:10,9))
 i=intersect(select,1:10)
 pc=prcomp(M[select,],center=TRUE,scale.=TRUE)
 df=data.frame(pc$x[match(i,select),1:2])
 y=lapply(Mats,function(dm){
  model=dbrda(as.dist(dm[i,i])~PC1+PC2,data=df)
  set.seed(42)
  c(r=RsquareAdj(model)$r.squared,p=anova(model,permutations=999)[["Pr(>F)"]][1])
 })
 bh=p.adjust(sapply(y,function(a)a[2]),'BH')
 models[[test]]=data.frame(scenario=test,PCA_n=length(select),surface_n=length(i),response=c("Gene","KO"),R2=sapply(y,function(z) z[1]),p=sapply(y,function(z)z[2]),BH=bh)
}
fwrite(rbindlist(models),"validation/observed.tsv",sep="\t")
writeLines(capture.output(sessionInfo()),"validation/software.txt")
message("Validation complete.")
