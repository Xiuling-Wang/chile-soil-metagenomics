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
journal_files <- file.path(args[1],c("Tables_S1-S4.xlsx","Supplementary_Data_S1.xlsx"))
article <- any(file.exists(journal_files))
if (article && !all(file.exists(journal_files))) stop("Provide both journal supplements: Tables_S1-S4.xlsx and Supplementary_Data_S1.xlsx")
tab <- if (article) journal_files[1] else file.path(args[1],"Tables_C1-C4_Metagenomics.xlsx")
dat <- if (article) journal_files[2] else file.path(args[1],"Data_C1_Metagenomics.xlsx")
table_name <- function(n) paste0(if (article) "Table S" else "Table C", n)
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
c1 <- sheet(table_name("1A"),"A3:T18",tab)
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
message("Using ",basename(tab)," and ",basename(dat))
# Table S1A (C1A in the dissertation) contains observations. Reconstruct only the missing PCA cells.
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
ref <- sheet(table_name("3B"),"A3:H19",tab)
key <- function(u) {
  # Article tables show the site after C01. Older workbook keys omit it.
  if (article) u[[3]] <- sub("C01 (AZ)", "C01", u[[3]], fixed=TRUE)
  do.call(paste,unname(as.list(u[1:3])))
}
result <- result[match(key(ref),key(result)),]
stopifnot(!anyNA(result),!anyDuplicated(key(result)))
if (article) result$comparison <- ref[[3]]
save_table(result,if (article) "S3B_environment.tsv" else "C3B_environment.tsv")
agree(result[4:8],ref[4:8],table_name("3B"))
message("Matched 144 observations, 21 estimates, 66 group means, soil PCA and 16 model fits.")

# MAG contribution is calculated within each library before averaging by group.
tax <- sheet(table_name("4"),"A3:Q231",tab)
mg <- sheet("MAG_by_sample","A3:AE231")
mc <- sheet("MAG_comparisons","A3:X23")
calls <- sheet("MAG_calls","A3:L2266")
reads <- sheet("MAG_reads","A3:Q231")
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
ko_files <- if (article) rep(dat, length(labels)) else file.path(args[1], c("Data_C2_Surface_sites.xlsx", "Data_C3_NA_depth.xlsx", "Data_C4_NA_complete_pits.xlsx"))
stopifnot(all(file.exists(ko_files)))
stat <- do.call(rbind,lapply(seq_along(labels),function(k) {
  u <- sheet(labels[k],paste0("A4:G",nko[k]+4L),src=ko_files[k])
  stopifnot(!anyNA(u[[6]]),!anyDuplicated(u[[1]]))
  fdr <- p.adjust(u[[6]],"BH")
  agree(fdr,u[[7]],labels[k])
  data.frame(analysis=labels[k],n=nrow(u),BH_below_005=sum(fdr<0.05))
}))
agree(stat[2:3],sheet("Summary","A3:D6")[2:3],"KO totals")
save_table(stat,"KO_omnibus.tsv")
# Distinguish the two illustrated genomes from lineage-wide marker frequencies.
selected <- c("MAG138","MAG156")
ii <- match(selected,mag)
stopifnot(!anyNA(ii),act[ii[1]],ad3[ii[2]])
example <- data.frame(MAG=selected,lineage=tax[[10]][ii],
                      pstS=has("pstS")[ii],ppk1=has("ppk1")[ii],phoD=has("phoD")[ii])
save_table(example,"P_marker_examples.tsv")
lineages <- list(Actinomycetota=act,AD3=ad3)
lin <- do.call(rbind,lapply(names(lineages),function(k) {
  j <- lineages[[k]]
  data.frame(lineage=k,recovered_MAGs=sum(j),pstS=sum(j & has("pstS")),
             ppk1=sum(j & has("ppk1")),pstS_and_ppk1=sum(j & pair),
             phoD=sum(j & has("phoD")))
}))
stopifnot(all(lin$recovered_MAGs==sizes[5:6]),all(lin$pstS_and_ppk1==sizes[7:8]),
          all(lin$phoD==sizes[9:10]))
# Count each genome once per carrier set. Use read coverage across all MAGs as the denominator.
pcols <- sheet("MAG_by_sample","AF3:AR231")
pc <- sheet("MAG_comparisons","A3:X30")[21:27,]
stopifnot(nrow(pcols)==length(mag),all((pcols[[2]]>0)==has("pstS")),
          all((pcols[[6]]>0)==has("ppk1")),all((pcols[[7]]>0)==has("phoD")))
four <- rowSums(as.matrix(pcols[2:5])>0)==4L
joint <- four & has("ppk1")
stopifnot(all(as.integer(pair)==pcols[[8]]),all(as.integer(four)==pcols[[9]]),
          all(as.integer(joint)==pcols[[10]]))
Psets <- rbind(has("pstS"),has("ppk1"),four,joint,act & joint,ad3 & joint,has("phoD"))
rownames(Psets) <- pc[[1]]
amount <- Psets %*% x
chk <- cbind(group_mean(amount),amount)
agree(rowSums(Psets),pc[[2]],"phosphate carrier counts")
agree(chk,pc[3:23],"phosphate carrier percentages")
save_table(data.frame(set=pc[[1]],n=rowSums(Psets),chk,check.names=FALSE),
           "P_carrier_abundance.tsv")
lin$all_four_Pst <- vapply(lineages,function(z)sum(z & four),integer(1))
lin$all_four_Pst_and_ppk1 <- vapply(lineages,function(z)sum(z & joint),integer(1))
save_table(lin,"P_marker_lineages.tsv")
ii4 <- match(c("NA-S","NA-M","NA-D"),groups)
top <- data.frame(layer=groups[ii4],both=colSums(ranks[,ii4]<=5 & pair),
                  all_five=colSums(ranks[,ii4]<=5 & joint))
stopifnot(sum(pair)==132L,sum(joint)==112L,sum(ad3 & joint)==47L)
ref5 <- as.data.frame(read_excel(dat,sheet="Summary",range=if(article) "A47:C50" else "A37:C40"))
agree(top[2:3],ref5[2:3],"NA top-five phosphate traits")
if (article) {
  top$joint_share_pct <- colSums(gx[,ii4] * (ranks[,ii4] <= 5 & joint))
  share <- read_excel(dat, sheet="Summary", range="E47:E50")
  agree(top$joint_share_pct,share[[1]],"joint carriers among the top five as a share of total abundance")
  heat <- sheet("Heatmap_TPM","A4:R63")
  stopifnot(nrow(heat)==59L, !anyDuplicated(heat[[2]]), identical(names(heat)[4:18],id))
  src <- file.path(here,"..","study_inputs","counts","curated_feature_sample_TPM.tsv.gz")
  markers <- read.delim(src,na.strings="")
  m <- subset(markers, tier=="primary" & analysis_variant=="primary_marker_fractional")
  k <- paste(m$marker,m$sample_id)
  stopifnot(nrow(m)==885L,!anyDuplicated(k))
  ord <- match(as.vector(outer(heat[[2]],id,paste)),k)
  stopifnot(!anyNA(ord))
  agree(heat[4:18],m$TPM[ord],"screened heatmap TPM")
  message("Matched 885 heatmap cells and all three top-five contributions.")
}
save_table(top,"P_top_five_NA.tsv")
message("Matched 147 additional carrier percentages and the NA top-five counts.")


# Distinguish per-genome carriage, within-family frequency by abundance,
# and the family's contribution to the NA minus SG topsoil difference.
sxc <- has("soxC")
nORF <- tabulate(match(calls[[1]][calls[[2]]=="soxC"],mag),nbins=length(mag))
stopifnot(all((nORF>0)==sxc),sum(nORF)==25L,sum(sxc)==10L,sum(sox)==4L)
ss <- if(article) "AS3:AS231" else "AV3:AV231"
new <- sheet("MAG_by_sample",ss)
check_new <- identical(names(new),"soxC ORFs")
if(check_new) agree(nORF,new[[1]],"soxC ORFs")
save_table(data.frame(MAG=mag,family=tax[[13]],soxC_ORFs=nORF,check.names=FALSE),
           "soxC_membership.tsv")
select <- list(all=rep(TRUE,length(mag)),
               assembly=!(tax[[8]] %in% c("C03","C18")),
               quality=tax[[2]]>=90 & tax[[3]]<5)
stopifnot(all(vapply(select,sum,integer(1))==c(228,182,60)))
sox_out <- list()
both_out <- list()
lin_out <- list()
for (key in names(select)) {
  keep <- select[[key]]
  scaled <- 100*sweep(x,2,colSums(x[keep,,drop=FALSE]),"/")
  share <- function(flag) colSums(scaled[keep & flag,,drop=FALSE])
  val <- rbind(share(sxc),share(sox),share(sxc & !fam))
  ns <- c(sum(keep & sxc),sum(keep & sox),sum(keep & sxc & !fam))
  surf <- group_mean(val)[,c("SG","LC","NA-S")]
  gap <- surf[,3]-surf[,1]
  stopifnot(abs(gap[1]-sum(gap[2:3]))<1e-8,gap[1]>0)
  st <- data.frame(reference=key,MAGs=sum(keep),
                   carriers=c("All","Xanthobacteraceae","Other"),n=ns,
                   SG=surf[,1],LC=surf[,2],NA_topsoil=surf[,3],
                   NA_minus_SG_pp=gap,share_of_gap_pct=100*gap/gap[1])
  sox_out[[key]] <- st
  if(key=="all" && check_new) {
    cmp_sox <- sheet("MAG_comparisons","A34:G37")
    agree(st[4:9],cmp_sox[2:7],"soxC topsoil contrasts")
    all_sox <- sheet("MAG_comparisons","A3:X31")[28,]
    agree(c(group_mean(val)[1,],val[1,]),all_sox[3:23],"all soxC carriers")
  }
  sample_ids <- which(group %in% c("NA-S","NA-M","NA-D"))
  joint_total <- share(joint)[sample_ids]
  both <- share(joint & has("phoD"))[sample_ids]
  stopifnot(all(joint_total>0))
  both_out[[key]] <- data.frame(reference=key,MAGs=sum(keep),sample=id[sample_ids],
                                  Pst_Ppk1_pct=joint_total,also_phoD_pct=both,
                                  phoD_within_Pst_Ppk1_pct=100*both/joint_total)
  # The phylum contributing the most joint-carrier abundance can differ
  # from the leading phylum among all genomes in the selected set.
  lineage <- tax[[10]]
  lineage[ad3] <- "AD3"
  stopifnot(!anyNA(lineage[joint]))
  w <- keep & joint
  by_phylum <- rowsum(scaled[w,sample_ids,drop=FALSE], lineage[w])
  agree(colSums(by_phylum), joint_total, "carrier abundance by phylum")
  leading <- apply(by_phylum,2,function(v) {
    f <- names(v)[v == max(v)]
    if (length(f) != 1L) stop("Tied carrier contributions")
    f
  })
  part <- function(flag) share(joint & flag)[sample_ids]
  outside <- part(!ad3)
  phod <- has("phoD")
  stopifnot(all(outside>0),!any(w & ad3 & phod))
  # Numerators include only carriers with phoD. All shares in this block
  # use the combined abundance of joint carriers outside AD3 as denominator.
  pho_part <- function(flag) 100 * part(!ad3 & phod & flag) / outside
  pseudo <- lineage=="Pseudomonadota"
  lin_out[[key]] <- data.frame(reference=key, MAGs=sum(keep),
    pit=sub("^NB","NA",si[[4]][sample_ids]), sample=id[sample_ids],
    depth_cm=si[[5]][sample_ids], carriers_pct=joint_total,
    Actinomycetota_pct=part(act), AD3_pct=part(ad3), Pseudomonadota_pct=part(pseudo),
    other_phyla_pct=part(!act & !ad3 & !pseudo), non_AD3_pct=outside,
    leading_phylum=leading, phoD_within_non_AD3_pct=100*both/outside,
    phoD_Actinomycetota_pp=pho_part(act), phoD_Pseudomonadota_pp=pho_part(pseudo),
    phoD_Chloroflexota_pp=pho_part(lineage=="Chloroflexota"), row.names=NULL)
}
save_table(do.call(rbind,sox_out),"soxC_topsoil.tsv")
overlap <- do.call(rbind,both_out)
if(!article && "P_overlap" %in% readxl::excel_sheets(dat)) {
  ov <- sheet("P_overlap","A3:I27")
  stopifnot(identical(ov[[2]],overlap$sample))
  agree(ov[[1]],overlap$MAGs,"reference sets")
  agree(ov[5:7],overlap[4:6],"Pst, Ppk1 and phoD denominators")
}
save_table(overlap,"P_overlap.tsv")
# Match only complete endpoint pairs within each pit and reference set.
ph <- do.call(rbind,lin_out)
agree(ph$carriers_pct, rowSums(ph[7:10]), "joint-carrier contributions")
agree(ph$phoD_within_non_AD3_pct, rowSums(ph[14:16]), "non-AD3 co-carriers")
e <- which(ph$depth_cm=="60–80")
s0 <- which(ph$depth_cm=="5–10")
key_pit <- paste(ph$reference,ph$pit)
stopifnot(!anyDuplicated(key_pit[s0]),!anyDuplicated(key_pit[e]),length(e)==6L)
b <- s0[match(key_pit[e],key_pit[s0])]
stopifnot(!anyNA(b))
diff_pp <- function(v) v[e]-v[b]
delta <- data.frame(reference=ph$reference[e], MAGs=ph$MAGs[e], pit=ph$pit[e],
    topsoil=ph$sample[b], deep=ph$sample[e], carriers_pp=diff_pp(ph$carriers_pct),
    AD3_pp=diff_pp(ph$AD3_pct), non_AD3_pp=diff_pp(ph$non_AD3_pct),
    Actinomycetota_pp=diff_pp(ph$Actinomycetota_pct),
    Pseudomonadota_pp=diff_pp(ph$Pseudomonadota_pct),
    other_phyla_pp=diff_pp(ph$other_phyla_pct),
    topsoil_leader=ph$leading_phylum[b], deep_leader=ph$leading_phylum[e],
    phoD_within_non_AD3_pp=diff_pp(ph$phoD_within_non_AD3_pct))
agree(delta$carriers_pp,delta$AD3_pp+delta$non_AD3_pp,"net change by pit")
save_table(ph,"P_lineages.tsv")
save_table(delta,"P_pit_changes.tsv")
if(article) {
  # Earlier workbooks lack the endpoint blocks. Reconstruct the same
  # summaries from counts and check each available block in the article.
  last <- nrow(read_excel(dat,sheet="P_carriers",col_names=FALSE,col_types="text"))
  if(last>=71L) {
    for (k in seq_along(select)) {
      r <- c(30,41,52)[k]
      o <- sheet("P_carriers",sprintf("A%d:K%d",r,r+8))
      ii <- which(ph$reference==names(select)[k])
      stopifnot(identical(o[[1]],ph$sample[ii]),identical(o[[2]],ph$pit[ii]))
      agree(cbind(ph[ii,c(6,11)],overlap[ii,5:6],ph[ii,13:16]),o[4:11],"P and phoD carrier shares")
    }
    a <- sheet("P_carriers","A63:K69")
    agree(cbind(delta[6],delta[8],diff_pp(overlap[[5]]),diff_pp(overlap[[6]]),
                delta[14],sapply(ph[14:16],diff_pp)), a[4:11], "within-pit co-carriage")
  }
  if(last>=98L) {
    ix <- as.vector(rbind(b,e))
    a <- sheet("P_carriers","A75:K87")
    stopifnot(identical(a[[2]],ph$pit[ix]),identical(a[[3]],ph$sample[ix]),
              identical(a[[4]],ph$depth_cm[ix]),identical(a[[11]],ph$leading_phylum[ix]))
    agree(a[c(1,5:10)],ph[ix,c(2,6:11)],"endpoint carriers by phylum")
    a <- sheet("P_carriers","A90:K96")
    stopifnot(identical(a[[2]],delta$pit),identical(a[[10]],delta$topsoil_leader),
              identical(a[[11]],delta$deep_leader))
    agree(a[c(1,4:9)],delta[c(2,6:11)],"endpoint differences by phylum")
  }
}
# Figure 6A contrasts compare each of C13 and C14 with C15.
p_part <- rbind(joint,joint & act,joint & ad3,joint & tax[[10]]=="Pseudomonadota")
p_rel <- p_part %*% x
p_delta <- t(p_rel[,c("C13","C14")]-p_rel[,"C15"])
p_diff <- data.frame(comparison=c("C13-C15","C14-C15"),total=p_delta[,1],
                     Actinomycetota=p_delta[,2],AD3=p_delta[,3],
                     Pseudomonadota=p_delta[,4],other=p_delta[,1]-rowSums(p_delta[,2:4]))
if("P_carriers" %in% readxl::excel_sheets(dat)) {
  foot <- if(article) "D21:H23" else "D132:H134"
  if(check_new) agree(p_diff[2:6],sheet("P_carriers",foot),"within-layer phosphate contrasts")
}
save_table(p_diff,"P_contrasts_pp.tsv")
message("Reconstructed soxC carriers, two within-layer contrasts and 24 phosphorus summaries.")

writeLines(capture.output(sessionInfo()),file.path(out,"session.txt"))
message("Matched all 228 marker summaries and 22,138 omnibus KO adjustments.")
