wanted <- c(edgeR="4.6.3", limma="3.64.3", statmod="1.5.1", vegan="2.7-2",
            permute="0.9-8", readxl="1.4.5", data.table="1.17.8")
if (getRversion() != "4.5.1") message("Study environment used R 4.5.1")
for (k in names(wanted)) {
  if (!requireNamespace(k, quietly=TRUE) || packageVersion(k) != wanted[[k]]) {
    stop("Use ", k, " ", wanted[[k]], " in a project library")
  }
  message(k, " ", wanted[[k]])
}
