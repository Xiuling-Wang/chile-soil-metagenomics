# Descriptive checks for screened markers and whole-KO tests. Run after carriers.py.
suppressPackageStartupMessages({library(data.table);library(edgeR)})
setDTthreads(2)
options(digits=12)
set.seed(42)
h='study_inputs/counts/'
rd=function(n,head=TRUE)fread(cmd=paste('gzip -dc',paste0(h,n,'.tsv.gz')),header=head,na.strings='')
g=rd("gene_counts"); ids=names(g)[-1]; mat=as.matrix(g[,..ids])
len=rd('gene_lengths',FALSE)
ann=rd("gene_to_KO")
labels=fread(cmd="gzip -dc study_inputs/audit/eggNOG_candidates.tsv.gz",na.strings="")
dec=fread('validation/eggNOG_decisions.tsv',na.strings="")
x=merge(merge(ann,labels,by=c('GeneName','KO')),dec,by=c('GeneName','KO'))
x=unique(x,by=c('GeneName','KO'))
x[,nt:=len[[2]][match(GeneName,len[[1]])]]
k=readRDS(paste0(h,'KO_counts_15.rds')); m=as.matrix(as.data.frame(k)[,ids]);rownames(m)=k$KO
a=mat[match(x$GeneName,g$GeneName),,drop=FALSE]/x$n_valid_KO
v=rowsum(a,x$KO)
stopifnot(max(abs(m[rownames(v),]-v))<1e-6)
x[,ct:=rowSums(a)]

writeout=function(d,n)fwrite(d,paste0('validation/',n,'.tsv'),sep='\t')
reg=rd('curated_marker_registry')[tier=='primary']
xx=x[KO%in%reg$KO & tier=='primary']
stat=xx[,.(Candidates=.N,Passing=sum(pass),Allocated=sum(ct),Passing_counts=sum(ct[pass==1]),Percent=100*sum(ct[pass==1])/sum(ct)),by=.(KO,rule)]
writeout(stat[order(KO)],'Marker_scope')
z=xx[KO%in%c("K02361","K00436","K10535"),.(Genes=.N,Allocated=sum(ct)),by=.(KO,Name,pass)]
z[,Percent:=100*Allocated/sum(Allocated),by=KO]
writeout(z[order(KO,Name)],'Name_breakdown')
# Replace only K00436 with its screened counts. Rerun the original abundance filter.
off=fread(paste0(h,'TMM_offsets.tsv'))
hox=colSums(a[x$KO=='K00436' & x$pass==1,,drop=FALSE])
mm=m
mm['K00436',]=hox
fil=rbindlist(lapply(c('A_surface','AB_depth','AB_complete_depth'),function(key){
 dm=fread(paste0(h,'KO_design_',key,'.tsv'));id=dm$sample_id
 oo=off[analysis==key];stopifnot(all(oo$sample_id==id))
 check=function(val) filterByExpr(DGEList(val[,id],lib.size=oo$full_catalog_library_size,norm.factors=oo$norm_factor),design=as.matrix(dm[,-1]),min.count=10)[which(rownames(val)=='K00436')]
 data.table(Model=key,Whole_KO=check(m),Screened=check(mm))
}))
stopifnot(!any(fil$Screened))
writeout(fil,'K00436_filter')
tpm=rd("curated_feature_sample_TPM")[analysis_variant=="primary_marker_fractional" & tier=="primary"]
sets=list(All_four=c('K00216','K01252','K02361','K02363'),Without_K02361=c('K00216','K01252','K02363'),K02361='K02361')
endpts=rbindlist(lapply(names(sets),function(tag){
 vals=tpm[marker%in%sets[[tag]],sum(TPM),by=sample_id]
 vals=setNames(vals$V1,vals$sample_id)
 s=vals[c('C10','C11')];d=vals[c('C16','C17')]
 data.table(Panel=tag,Profile=c("NA1","NA2","Mean"),Surface_TPM=c(s,mean(s)),Deep_TPM=c(d,mean(d)))
}))
endpts[,Change_percent:=100*(Deep_TPM/Surface_TPM-1)]
writeout(endpts,'Isochorismate')
surf=off[analysis=="AZ_descriptive_surface"]
pst=merge(surf,tpm[marker=='K02040',.(sample_id,TPM)],by='sample_id')
stopifnot(nrow(pst)==10)
pst[,CPM:=1e6*m['K02040',sample_id]/effective_library_size]
writeout(pst[,.(sample_id,CPM,CPM_rank=rank(-CPM),TPM,TPM_rank=rank(-TPM))],'Pst_surface')
print(fil);print(endpts);print(pst)
