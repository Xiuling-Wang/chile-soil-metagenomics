# Run from the repository root after the soil and composition analyses.
library(vegan)
read_tsv <- function(path) read.delim(path, row.names=1, check.names=FALSE)
D <- as.matrix(read_tsv("soil_analysis/inputs/KO_Hellinger_Bray_15.tsv"))
soil <- read_tsv("soil_results/soil_PCA_scores.tsv")
pca <- prcomp(read_tsv("soil_results/soil_PCA_inputs.tsv"), scale.=TRUE)
soil_pct <- 100 * pca$sdev[1:2]^2 / sum(pca$sdev^2)
sites <- read.delim("validation/S3A.tsv")
env <- read.delim("soil_results/S3B_environment.tsv")
xy <- read.delim("study_inputs/plot_data/KO_PCoA.tsv", na.strings="")
loadings <- read_tsv("study_inputs/plot_data/environment_PCA_loadings.tsv")
current <- read_tsv("soil_results/soil_PCA_loadings.tsv")
stopifnot(max(abs(as.matrix(current)-as.matrix(loadings[,1:2])))<1e-7)
results <- list()
for (s in c("surface", "depth")) {
  x <- xy[xy$scope==s, ]
  id <- x$sample_id
  d <- as.dist(D[id,id])
  a <- wcmdscale(d, k=2, eig=TRUE, add="lingoes")
  # Axis signs are arbitrary, but pairwise relationships must be unchanged.
  stopifnot(max(abs(as.dist(dist(x[,c("Axis1","Axis2")])) - dist(a$points))) < 1e-7)
  b <- dbrda(d ~ PC1 + PC2, data=soil[id, ])
  constrained <- eigenvals(b, model="constrained")
  coord <- read_tsv(paste0("study_inputs/plot_data/KO_",s,"_dbRDA_coordinates.tsv"))
  stopifnot(setequal(rownames(coord), id))
  stopifnot(max(abs(dist(coord[id,]) - dist(scores(b,display="sites",scaling=2))))<1e-6)
  pc <- 100*a$eig[1:2]/sum(a$eig)
  db <- 100*constrained/sum(constrained)
  u <- subset(sites, method=="HB" & key==s & m=="KO")
  v <- subset(env, scenario=="11 properties" & response=="KO composition" & n==length(id))
  stopifnot(nrow(u)==1, nrow(v)==1, abs(v$r2 - b$CCA$tot.chi/b$tot.chi)<1e-7)
  results[[s]] <- data.frame(scope=s, method=c("PCoA","dbRDA"), R2=c(u$R2,v$r2),
    adjusted_p=c(u$BH,v$BH),axis1=c(pc[1],db[1]),axis2=c(pc[2],db[2]),
    soil_PC1=soil_pct[1],soil_PC2=soil_pct[2])
}
out <- do.call(rbind, results)
write.table(out, "validation/ordination_labels.tsv",sep="\t",quote=FALSE,row.names=FALSE)
print(out)
