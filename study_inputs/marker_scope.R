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

# Retain the nine-library surface contrast and show the other libraries separately.
surface_ids=off[analysis=="A_surface",sample_id]
source("study_inputs/sample_key.R")
meta=read_sample_key()
stopifnot(identical(surface_ids,sprintf("C%02d",4:12)), setequal(ids,meta$sample_id))
idx=which(x$KO=="K05922")
shared=x$GeneName[idx] %in% ann[KO=="K06281",GeneName]
single=idx[!shared]
single=single[order(x$GeneName[single])]
stopifnot(length(idx)==40L,sum(shared)==36L,all(x$n_valid_KO[single]==1L))
hd=data.table(Sample=ids,Total=colSums(a[idx,ids,drop=FALSE]),
              Also_K06281=colSums(a[idx[shared],ids,drop=FALSE]))
hd[,Other:=Total-Also_K06281]
for (gidx in single) hd[,(x$GeneName[gidx]):=as.numeric(a[gidx,ids])]
stopifnot(all(hd$Other>=0),max(abs(hd$Total-m["K05922",ids]))<1e-6,
          all(hd$Other==rowSums(hd[,x$GeneName[single],with=FALSE])))
surface=hd[match(surface_ids,Sample)]
subtotal=surface[,lapply(.SD,sum),.SDcols=setdiff(names(hd),"Sample")]
subtotal[,Sample:="C04-C12"]
hd=rbindlist(list(surface,subtotal,hd[!Sample%in%surface_ids][order(Sample)]),use.names=TRUE)
hd[,Shared_percent:=fifelse(Total>0,100*Also_K06281/Total,NA_real_)]
hd[,Other_percent:=fifelse(Total>0,100*Other/Total,NA_real_)]
hd[,Pit:=meta$pit[match(Sample,meta$sample_id)]]
hd[,Depth_cm:=meta$depth_cm[match(Sample,meta$sample_id)]]
hd[Sample=="C04-C12",`:=`(Pit="Subtotal",Depth_cm="5-10")]
setcolorder(hd,c("Sample","Total","Also_K06281","Other","Shared_percent","Other_percent",
                 "Pit","Depth_cm",x$GeneName[single]))
writeout(hd,"K05922_allocation")

# Exploratory context for K02361. Retain the omnibus FDR over the entire tested set.
markers=c(K02551="menD",K08680="menH",K02549="menC",K02548="menA",K03183="ubiE")
fits=list(Primary=fread("KO_results/AB_depth_omnibus.tsv"),
          KO_reference=fread("validation/mult_AB_depth.tsv"),
          Without_C10=fread("validation/influence.tsv")[omit=="C10"],
          Complete_pits=fread("KO_results/AB_complete_depth_omnibus.tsv"))
setnames(fits$KO_reference,"q","FDR")
qcontext=rbindlist(lapply(names(fits),function(key){
 tab=fits[[key]][match(names(markers),KO)]
 stopifnot(identical(tab$KO,names(markers)))
 tab[,.(Model=key,KO,Gene=unname(markers),logFC.group20_40cm,logFC.group60_80cm,FDR)]
}))
writeout(qcontext,"Quinone_context")
