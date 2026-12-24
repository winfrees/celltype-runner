# The labelled kidney cells of "Integration of spatial protein imaging and transcriptomics in the human
# kidney tracks the regenerative potential of proximal tubules" (Science Advances 2025, doi:10.1126/sciadv.adv8918)
# as a table for the method `trees`. The data are on Zenodo (record 15468171, CC-BY-4.0).
#
#   Rscript kidney_codex_labels.R kidney-codex-labelled.csv
#
# 169,802 CODEX cells of 9 samples, with 17 markers. The files number the 20 clusters without naming them.
# The names below are the class names in the authors' script (Github_codex.Rmd, figure 7), in the order that
# script gives the clusters (louvain.reorder, figure 1). That match is ours; the marker means agree with it.
out <- commandArgs(TRUE)[1]
if (is.na(out)) stop("give the name of the .csv file to write")
url <- "https://zenodo.org/api/records/15468171/files/%s/content"
fetch <- function(name) {
  f <- tempfile()
  on.exit(unlink(f))
  options(timeout = 600)
  download.file(sprintf(url, name), f, mode = "wb", quiet = TRUE)
  readRDS(f)
}
cells <- fetch("datacombinednamedv1")           # mean intensities
found <- fetch("all.data.subset.embeddingv3")   # the same cells, scaled, with their cluster
stopifnot(all(cells$Biopsy == found$Biopsy), all(cells$Object == found$Object))

reorder <- c(11, 10, 3, 7, 20, 5, 6, 12, 17, 8, 15, 13, 14, 19, 16, 1, 18, 2, 9, 4)
types <- c("Vessel/fibroblast", "Glomerulus", "Vessel/fibroblast", "Endothelium", "Endothelium",
           "PT THY1+", "PT", "PT", "PT PROM1+", "PT", "TAL", "TAL", "Distal nephron", "Distal nephron",
           "T cell", "unassigned", "Myeloid", "unassigned", "unassigned", "unassigned")   # Mixed, Undef1-3

markers <- names(cells)[1:17]
x <- cells[markers]
# the names in KPMP's CODEX panels
kpmp <- c(a.sma = "aSMA", E.Cadherin = "E-cadherin", UMOD = "Uromodulin")
names(x) <- ifelse(markers %in% names(kpmp), kpmp[markers], markers)
write.csv(data.frame(cell = paste0(cells$Biopsy, "-", cells$Object), type = types[reorder[as.integer(found$louvain)]],
                     sample = cells$Biopsy, x, check.names = FALSE), out, row.names = FALSE)
