# NB in the original models and NA in the paper both denote Nahuelbuta.
# Only the two identifier columns have this convention.
read_sample_key <- function(file = "study_inputs/counts/samples.tsv") {
  key <- read.delim(file, colClasses="character", na.strings="", check.names=FALSE)
  if (!identical(names(key), c("sample_id","site","pit","depth_cm")) ||
      anyNA(key) || any(trimws(as.matrix(key)) == ""))
    stop("The sample key contains blank fields or unexpected columns")
  key$site[key$site == "NB"] <- "NA"
  key$pit <- sub("^NB([1-3])$", "NA\\1", key$pit)
  expected <- data.frame(
    sample_id=sprintf("C%02d", c(1,4:17)),
    site=rep(c("AZ","SG","LC","NA"), c(1,3,3,8)),
    pit=c("AZ1", paste0("SG",1:3), paste0("LC",1:3), rep(paste0("NA",1:3),2), "NA1","NA2"),
    depth_cm=rep(c("5-10","20-40","60-80"), c(10,3,2)))
  if (!identical(key,expected))
    stop("Sample ID, site, pit, order or depth differs from the study design")
  key
}
