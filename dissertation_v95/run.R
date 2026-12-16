# Reproduce soil summaries, soil axes and gene/KO models from the released tables.
suppressPackageStartupMessages({
  library(readxl)
  library(vegan)
  library(permute)
})
options(stringsAsFactors=FALSE,digits=15)
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=2L) stop("Supply the supplement directory and an output directory")
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=",commandArgs(),value=TRUE)[1])))
out <- args[2]
dir.create(out,showWarnings=FALSE,recursive=TRUE)
tab <- file.path(args[1],"Tables_C1-C4_Metagenomics.xlsx")
dat <- file.path(args[1],"Data_C1_Metagenomics.xlsx")
sheet <- function(nm,rg,src=dat) as.data.frame(read_excel(src,sheet=nm,range=rg))
save_table <- function(x, filename) {
  write.table(x, file.path(out, filename), sep="\t", row.names=FALSE, quote=FALSE, na="")
}
agree <- function(x, y, tag, tol = 1e-8) {
  x <- as.numeric(as.matrix(x))
  y <- as.numeric(as.matrix(y))
  if (length(x)!=length(y) || !identical(is.na(x), is.na(y)) ||
      any(abs(x-y) > tol, na.rm=TRUE)) stop("Mismatch in ", tag)
}

si <- sheet("Soil_inputs","A3:T18")
c1 <- sheet("Table C1A","A3:T18",tab)
donor <- sheet("Soil_donors","A3:I24")
sm <- sheet("Soil_means","A3:E69")
rot <- sheet("Soil_means","A73:C84")
id <- si[[1]]
group <- si[[2]]
groups <- c("AZ","SG","LC","NA-S","NA-M","NA-D")
stopifnot(identical(id,sprintf("C%02d",c(1,4:17))),identical(id,c1[[1]]),
          identical(group,rep(groups,c(1,3,3,3,3,2))),all(c1[[2]]==substr(group,1,2)),
          all(sub("^NB","NA",si[[4]])==paste0(c1[[2]],c1[[3]])),
          all(si[[5]]==sub("-","–",c1[[4]])))
obs <- as.matrix(c1[c(10:14,19,17,18,20,15,16)])
dimnames(obs) <- list(id,colnames(si)[10:20])
stopifnot(sum(!is.na(obs))==144,all(rowSums(is.na(obs))==si[[8]]))
# Table C1A contains observations. Reconstruct only the missing PCA cells.
X <- obs
for (i in seq_len(nrow(donor))) {
  sid <- donor[[1]][i]
  field <- donor[[2]][i]
  sources <- unlist(donor[i,c(4,6)],use.names=FALSE)
  vals <- as.numeric(unlist(donor[i,c(5,7)]))
  stopifnot(is.na(X[sid,field]),identical(is.na(sources),is.na(vals)))
  for(k in which(!is.na(sources))) {
    if(sources[k] %in% id) {
      agree(obs[sources[k],field],vals[k],"observed donor")
    } else {
      # Adjacent layers outside the 15-library panel, reported in Soil_donors.
      stopifnot(sid=="C11",sources[k] %in% c("NB1_lib3","NB3_lib3"))
    }
  }
  X[sid,field] <- mean(vals,na.rm=TRUE)
  agree(X[sid,field],donor[[8]][i],"donor estimate")
}
agree(X,si[10:20],"Soil_inputs")
stopifnot(!anyNA(X))
save_table(data.frame(sample=id,X,check.names=FALSE),"soil_PCA_inputs.tsv")
means <- do.call(rbind,lapply(colnames(obs),function(key) {
  gobs <- lapply(groups,function(g) na.omit(obs[group==g,key]))
  m <- vapply(gobs,mean,numeric(1))
  data.frame(property=key,group=groups,n=lengths(gobs),mean=m,z=as.numeric(scale(m)))
}))
stopifnot(identical(means$property,sm[[1]]),identical(sm[[2]],rep(
  c("AZ","SG","LC","NA 5–10 cm","NA 20–40 cm","NA 60–80 cm"),11)))
agree(means[3:5],sm[3:5],"observed soil means")
save_table(means,"soil_observed_means.tsv")
pca <- function(columns,rows=id) prcomp(X[rows,columns],scale.=TRUE,center=TRUE)
pc <- pca(1:11)
signs <- sign(colSums(pc$x[,1:2]*as.matrix(si[6:7])))
scores2 <- sweep(pc$x[,1:2],2,signs,"*")
load2 <- sweep(pc$rotation[,1:2],2,signs,"*")
agree(scores2,si[6:7],"PCA scores")
agree(load2,rot[2:3],"PCA loadings")
save_table(data.frame(sample=id,scores2),"soil_PCA_scores.tsv")
save_table(data.frame(property=colnames(X),load2),"soil_PCA_loadings.tsv")
print(round(100*pc$sdev[1:2]^2/sum(pc$sdev^2),2))
dists <- lapply(c("gene","KO"),function(k) {
  fn <- file.path(here,"inputs",paste0(k,"_Hellinger_Bray_15.tsv"))
  x <- as.matrix(read.delim(fn,row.names=1,check.names=FALSE))
  stopifnot(identical(rownames(x),id),identical(colnames(x),id),isSymmetric(x),all(diag(x)==0))
  x
})
sets <- list("Surface, including C01"=id[1:10],"Nahuelbuta depths"=id[8:15],
             "C01 excluded, PCA15 fixed"=id[2:10],"C01 excluded, PCA14 refitted"=id[2:10])
pit <- factor(si[[4]][8:15])
perm8 <- as.matrix(allPerms(8,control=how(blocks=pit)))
stopifnot(nrow(perm8)==71L,all(apply(perm8,1,function(x) all(pit[x]==pit))))
set.seed(42)
perm9 <- shuffleSet(9,nset=999,control=how(nperm=999))
fit_pair <- function(columns,j) {
  ids <- sets[[j]]
  axes <- pca(columns,if(j==4L) id[-1] else id)$x
  x <- data.frame(axes[ids,1:2])
  perm <- switch(as.character(length(ids)),"10"=999L,"9"=perm9,"8"=perm8)
  result <- lapply(seq_along(dists),function(k) {
    dis <- as.dist(dists[[k]][ids,ids])
    model <- dbrda(dis ~ PC1 + PC2,x)
    adj <- RsquareAdj(model)
    set.seed(42)
    p <- anova(model,permutations=perm)[["Pr(>F)"]][1]
    data.frame(scenario=paste(length(columns),"properties"),
               response=c("Gene composition","KO composition")[k],comparison=names(sets)[j],
               n=length(ids),r2=adj$r.squared,adj_r2=adj$adj.r.squared,p=p)
  })
  z <- do.call(rbind,result)
  z$BH <- p.adjust(z$p,"BH")
  z
}
spec <- list(1:11,c(1,2,3,8,10,11))
result <- do.call(rbind,lapply(1:4,function(j) rbind(fit_pair(spec[[1]],j),fit_pair(spec[[2]],j))))
ref <- sheet("Table C3B","A3:H19",tab)
key <- function(u) do.call(paste,unname(as.list(u[1:3])))
result <- result[match(key(ref),key(result)),]
stopifnot(!anyNA(result),!anyDuplicated(key(result)))
save_table(result,"C3B_environment.tsv")
agree(result[4:8],ref[4:8],"Table C3B")
message("Matched 144 observations, 21 estimates, 66 group means, soil PCA and 16 model fits.")

# MAG contribution is calculated within each library before averaging by group.
tax <- sheet("Table C4","A3:Q231",tab)
mg <- sheet("MAG_by_sample","A3:AE231")
mc <- sheet("MAG_comparisons","A3:X23")
calls <- sheet("MAG_calls","A3:L2266")
reads <- read.delim(file.path(args[1],"MAG_reads.tsv"),check.names=FALSE)
mag <- reads[[1]]
stopifnot(!anyDuplicated(mag),length(mag)==228L,identical(names(reads)[3:17],id),
          identical(mag,tax[[1]]),identical(mag,mg[[1]]),identical(as.numeric(reads[[2]]),tax[[4]]),
          all(reads[[2]]>0),identical(mg[[4]],tax[[8]]),sum(tax[[8]] %in% c("C03","C18"))==46L,
          nrow(calls)==2263L,all(calls[[1]] %in% mag))
coverage <- as.matrix(reads[,3:17])/reads[[2]]
rownames(coverage) <- mag
x <- 100*sweep(coverage,2,colSums(coverage),"/")
stopifnot(max(abs(colSums(x)-100))<1e-9)
group_mean <- function(z) vapply(groups,function(g) rowMeans(z[,group==g,drop=FALSE]),numeric(nrow(z)))
gx <- group_mean(x)
peak <- max.col(x,ties.method="first")
stopifnot(identical(id[peak],mg[[5]]),identical(groups[max.col(gx,ties.method="first")],mg[[9]]))
agree(x[cbind(seq_along(peak),peak)],mg[[6]],"peak abundance")
agree(gx,mg[10:15],"mean MAG percentages")
agree(x,mg[16:30],"sample MAG percentages")
ranks <- apply(-gx,2,rank,ties.method="first")
top5 <- apply(ranks,1,function(r) {
  hit <- which(r<=5L)
  if(!length(hit)) return(NA_character_)
  paste(sprintf("%s (%d)",groups[hit],r[hit]),collapse=", ")
})
stopifnot(identical(unname(top5),mg[[8]]))
symbols <- sub("/.*","",calls[[2]])
hits <- lapply(mag,function(g) unique(symbols[calls[[1]]==g]))
for (i in seq_along(hits)) {
  annotated <- if(is.na(mg[[7]][i])) character() else strsplit(mg[[7]][i],", ",fixed=TRUE)[[1]]
  stopifnot(setequal(hits[[i]],annotated))
}
save_table(data.frame(MAG=mag,peak_sample=id[peak],top_five=top5,gx,x,check.names=FALSE),
           "MAG_percentages.tsv")
has <- function(...) {
  targets <- c(...)
  vapply(hits,function(s) all(targets %in% s),logical(1))
}
fam <- tax[[13]] %in% "Xanthobacteraceae"
sox <- fam & has("soxC")
pair <- has("pstS","ppk1")
act <- tax[[10]] %in% "Actinomycetota"
ad3 <- tax[[10]] %in% "Dormibacterota (AD3)"
sets_mag <- rbind(fam,sox,sox & mag!="MAG122",pair,act,ad3,act & pair,ad3 & pair,
                  act & has("phoD"),ad3 & has("phoD"),ad3 & has("coxL","coxM","coxS"),
                  has("entC"),has("wza"),has("entC","wza"),tax[[9]] %in% "Archaea",
                  tax[[11]] %in% "Bathyarchaeia",tax[[14]] %in% "Nitrososphaera")
rownames(sets_mag) <- mc[[1]][1:17]
colnames(sets_mag) <- mag
save_table(data.frame(MAG=mag,t(sets_mag),check.names=FALSE),"MAG_membership.tsv")
totals <- sets_mag %*% x
numerators <- c(2,16,17)
denominators <- c(1,15,15)
shares <- rbind(totals,100*totals[numerators,]/totals[denominators,])
cmp <- cbind(group_mean(shares),shares)
sizes <- rowSums(sets_mag)
size <- c(sizes,sizes[numerators])
agree(size,mc[[2]],"carrier counts")
agree(cmp,mc[3:23],"carrier percentages")
stopifnot(identical(mc[[24]],c(rep("All 228 MAGs",17),"Xanthobacteraceae","Archaea","Archaea")))
save_table(data.frame(set=mc[[1]],n=size,cmp,denominator=mc[[24]],check.names=FALSE),
           "MAG_comparisons.tsv")
message("Matched 3,420 MAG percentages, top-five ranks, marker membership and 420 carrier estimates.")
# Marker abundance summaries. C01 represents AZ only. Use the fitted offsets
# of the surface analysis for the other sites, not the NA depth offsets.
ms <- sheet("Marker_samples","A4:M1365")
mm <- sheet("Marker_site_means","A4:I231")
agree(ms[[8]]*ms[[9]],ms[[10]],"effective library sizes",tol=1e-5)
cpm <- 1e6*ms[[7]]/ms[[10]]
agree(cpm,ms[[11]],"TMM CPM")
summ <- t(vapply(seq_len(nrow(mm)),function(i) {
  site <- mm[[3]][i]
  analysis <- if(site=="AZ") "AZ descriptive observation" else "Surface sites (SG, LC, NA)"
  keep <- ms[[1]]==analysis & ms[[3]]==site & ms[[5]]==mm[[1]][i]
  stopifnot(all(ms[[6]][keep]==mm[[2]][i]), !anyDuplicated(ms[[2]][keep]))
  c(n=sum(keep),mean_CPM=mean(cpm[keep]),mean_TPM=mean(ms[[13]][keep]),
    min_CPM=min(cpm[keep]),max_CPM=max(cpm[keep]))
},numeric(5)))
agree(summ,mm[4:8],"marker site means")
save_table(data.frame(mm[1:3],summ),"Marker_site_means.tsv")
# Recalculate the BH adjustment across every tested KO in each omnibus analysis.
labels <- c("Surface_sites","NA_depth","NA_complete_pits")
nko <- c(6934L,7704L,7500L)
stat <- do.call(rbind,lapply(seq_along(labels),function(k) {
  u <- sheet(labels[k],paste0("A4:G",nko[k]+4L))
  stopifnot(!anyNA(u[[6]]),!anyDuplicated(u[[1]]))
  fdr <- p.adjust(u[[6]],"BH")
  agree(fdr,u[[7]],labels[k])
  data.frame(analysis=labels[k],n=nrow(u),BH_below_005=sum(fdr<0.05))
}))
agree(stat[2:3],sheet("Summary","A3:D6")[2:3],"KO totals")
save_table(stat,"KO_omnibus.tsv")
writeLines(capture.output(sessionInfo()),file.path(out,"session.txt"))
message("Matched all 228 marker summaries and 22,138 omnibus KO adjustments.")
