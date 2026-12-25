# Run after the primary models, validation.R and the carrier and marker checks.
library(readxl)
file <- "supplements/Supplementary_Data_S1.xlsx"
sheet <- function(name, range) as.data.frame(read_excel(file, sheet = name, range = range))
read_tsv <- function(path) read.delim(path, na.strings = "", check.names = FALSE)
save_result <- function(x, name) {
  write.table(x, file.path("validation", name), quote = FALSE, row.names = FALSE, sep = "\t")
}
same <- function(a, b) {
  if (!isTRUE(all.equal(as.numeric(a), as.numeric(b), tolerance = 1e-8))) stop("Different values")
}

# SAMtools counts individual reads. CoveragePileup used physical coverage.
m <- read_tsv("soil_analysis/inputs/mapping_counts.tsv")
fm <- sheet("MAG_mapping", "A3:G18")
mg <- sheet("MAG_reads", "A3:Q231")
stopifnot(identical(fm[[1]], m$Sample), identical(names(mg)[3:17], m$Sample))
same(fm[[2]], m$reads_mapped)
same(fm[[3]], m$raw_total_sequences)
same(fm[[4]], 100 * m$reads_mapped / m$raw_total_sequences)
same(fm[[5]], m$reads_properly_paired)
same(fm[[6]], m$supplementary_alignments)
same(fm[[7]], m$pileup_physical)
m$from_stats <- with(m, reads_mapped - reads_properly_paired / 2 + supplementary_alignments)
m$from_genomes <- colSums(mg[3:17])
stopifnot(all(m$from_stats == m$from_genomes), all(m$from_stats == m$pileup_physical))
save_result(m, "mapping_units.tsv")

# Gene-catalogue vs KO-based TMM offsets, with the same tested KOs within a model.
registry <- read_tsv("study_inputs/counts/curated_marker_registry.tsv.gz")
key <- as.data.frame(read_excel("supplements/Tables_S1-S4.xlsx", "Table S2A", range = "A3:H73"))
stopifnot(nrow(key) == 70, !anyDuplicated(key$KO))
registry <- subset(registry, tier == "primary")
# The gene catalogue lists entC. Table S2A names both isochorismate synthase aliases.
registry$symbol[registry$KO == "K02361" & registry$symbol == "entC"] <- "entC/menF"
lookup <- match(key$KO, registry$KO)
stopifnot(identical(key$symbol, registry$symbol[lookup]))
category <- "PQQ biosynthesis genes and gcd"
stopifnot(setequal(key$symbol[key$category == category], c("gcd", paste0("pqq", LETTERS[1:5]))))
models <- c(A_surface = "Surface_sites", AB_depth = "NA_depth",
            AB_complete_depth = "NA_complete_pits")
marker <- sheet("Marker_sensitivity", "A4:G174")
overlap <- lapply(seq_along(models), function(i) {
  model <- names(models)[i]
  a <- read_tsv(paste0("KO_results/", model, "_omnibus.tsv"))
  b <- read_tsv(paste0("validation/mult_", model, ".tsv"))
  reported <- sheet(models[[i]], paste0("A4:K", nrow(a) + 4))
  stopifnot(!anyDuplicated(a$KO), !anyDuplicated(b$KO), setequal(a$KO,b$KO),
            setequal(a$KO, reported$KO), !anyDuplicated(reported$KO),
            identical(reported[[11]], key$symbol[match(reported$KO, key$KO)]))
  primary <- a$FDR < 0.05
  matched <- b$q[match(a$KO, b$KO)]
  shared <- primary & matched < 0.05
  panel <- a$KO %in% key$KO
  s <- marker[marker[[1]] == c("Surface sites", "NA depths", "Complete pits")[i], ]
  stopifnot(setequal(s[[2]], a$KO[panel]))
  same(s[[5]], a$FDR[match(s[[2]], a$KO)])
  same(s[[6]], matched[match(s[[2]], a$KO)])
  data.frame(model, tested = nrow(a), primary = sum(primary), shared = sum(shared),
             markers = sum(panel), primary_markers = sum(primary & panel),
             shared_markers = sum(shared & panel))
})
overlap <- do.call(rbind, overlap)
same(overlap$shared, c(850, 973, 0))
same(overlap$shared_markers, c(5, 6, 0))
save_result(overlap, "marker_overlap.tsv")

# Endpoint directions in the two complete profiles. These are descriptive comparisons.
a <- sheet("Category_endpoints", "A4:I37")
b <- sheet("Category_endpoints_TMM", "A4:J76")
a <- subset(a, category != "N fixation")
b <- subset(b, category != "Module total")
focal <- c("Assimilatory nitrate reduction", "Catecholate-related genes", "EPS and aggregation")
comparison <- merge(a[c(2,3,6,7)], b[c(1,3,4,7,8)], by = c("category","pit"))[c(1,2,5,3,4,6,7)]
stopifnot(nrow(comparison) == 60, !anyDuplicated(comparison[1:3]))
directions <- function(x) {
  x$screened_TPM <- sign(x[[5]] - x[[4]])
  x$whole_KO_TMM_CPM <- sign(x[[7]] - x[[6]])
  x
}
both <- aggregate(comparison[4:7], comparison[c("category","model")], mean)
both$pit <- "Two-pit mean"
d <- directions(rbind(comparison, both[names(comparison)]))
s <- d[d$category %in% focal, ]
stopifnot(nrow(s) == 18, all(s$screened_TPM == s$whole_KO_TMM_CPM),
          all(s$screened_TPM == ifelse(s$category == focal[1], -1, 1)))
save_result(d, "category_directions.tsv")

# Check gene carriage and abundance at the same taxonomic scale.
calls <- sheet("MAG_calls", "A3:L2266")
pqq <- unique(calls$MAG[grepl("^pqq[A-E]$", calls$Marker)])
gcd <- unique(calls$MAG[calls$KO == "K00117"])
wza <- unique(calls$MAG[calls$KO == "K01991"])
info <- sheet("MAG_by_sample", "A3:AR231")
stopifnot(identical(info$MAG, mg$MAG), length(pqq) == 67, identical(gcd, "MAG089"),
          !length(intersect(pqq,gcd)), length(wza) == 33)
ad3 <- info$MAG[grepl("Dormibacterota|AD3", info$Phylum)]
stopifnot(length(ad3) == 62, !length(intersect(ad3,wza)))
counts <- as.matrix(mg[3:17]) / mg[[2]]
rownames(counts) <- mg$MAG
percent <- function(x) 100 * sweep(x, 2, colSums(x), "/")
w <- colSums(percent(counts)[wza, , drop = FALSE])
carrier_sets <- sheet("MAG_comparisons", "A3:X23")
same(w, unlist(carrier_sets[carrier_sets[[1]] == "wza/gfcE",9:23], use.names = FALSE))
stopifnot(w["C16"] < w["C10"], w["C17"] < w["C11"])
save_result(data.frame(sample = names(w), carrier_percent = w), "wza_carriers.tsv")

# Rerank after rescaling existing assignments, without remapping reads.
joint <- info$MAG[info[[41]] == 1]
ids <- list(c("C10","C11","C12"), c("C13","C14","C15"), c("C16","C17"))
result <- lapply(c(228,182), function(n) {
  keep <- n == 228 | !info$Assembly %in% c("C03","C18")
  x <- percent(counts[keep,,drop = FALSE])
  stopifnot(nrow(x) == n)
  do.call(rbind, lapply(seq_along(ids), function(i) {
    averages <- rowMeans(x[,ids[[i]],drop = FALSE])
    top <- names(sort(averages, decreasing = TRUE))[1:5]
    hits <- intersect(top, joint)
    data.frame(MAGs = n, depth_cm = c("5-10","20-40","60-80")[i],
               top_five = paste(top, collapse = ","), carriers = length(hits),
               carrier_pct = sum(averages[hits]), all_carrier_pct = sum(averages[names(averages) %in% joint]))
  }))
})
summary <- sheet("MAG_sensitivity", "A4:D26")
for (i in seq_along(result)) {
  same(result[[i]]$carriers, summary[[i + 2]][17:19])
  same(result[[i]]$carrier_pct, summary[[i + 2]][20:22])
  same(result[[i]]$all_carrier_pct, summary[[i + 2]][1:3])
}
save_result(do.call(rbind, result), "ranked_Pst_Ppk1.tsv")
message("Matched mapping units, KO and marker overlap, endpoint directions, wza/gfcE and Pst carrier ranks.")
