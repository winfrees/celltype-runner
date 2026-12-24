# TACIT. See docs/contract.md for the files.
args <- commandArgs(trailingOnly = TRUE)
suppressPackageStartupMessages(library(jsonlite))
if (!identical(args, "--versions")) {
  s <- fromJSON(file.path(args[[2]], "settings.json"))
  Sys.setenv(R_PARALLELLY_AVAILABLECORES_SYSTEM = max(1, s$cores) + 1)      # TACIT uses all cores but one
}
suppressPackageStartupMessages({ library(Seurat); library(segmented); library(dplyr); library(future); library(TACIT) })
if (identical(args, "--versions")) {
  v <- function(p) as.character(packageVersion(p))
  cat(toJSON(list(R = as.character(getRversion()), TACIT = v("TACIT"), Seurat = v("Seurat"), segmented = v("segmented")),
             auto_unbox = TRUE), "\n")
  quit(save = "no")
}
out <- args[[2]]
x <- read.csv(file.path(args[[1]], "proteins", "intensities.csv"), check.names = FALSE, colClasses = c(cell = "character"))
m <- read.csv(args[[3]], check.names = FALSE, colClasses = "character", na.strings = NULL)
markers <- names(m)[-(1:2)]
codes <- sprintf("m%03d", seq_along(markers))
# TACIT recognises a subtype by its having all of its parent's markers and more
own <- as.matrix(m[markers]) == "1"
sig <- own
for (i in seq_len(nrow(m))) {
  t <- m$parent[i]
  while (t != "") { j <- match(t, m$type); sig[i, ] <- sig[i, ] | own[j, ]; t <- m$parent[j] }
}
if (anyDuplicated(sig)) stop("TACIT cannot tell apart types with the same markers of value 1: ",
                             paste(m$type[duplicated(sig) | duplicated(sig, fromLast = TRUE)], collapse = ", "))
use <- colSums(sig) > 0                     # TACIT does not use the value 0
if (sum(use) < s$dimensions) stop(sprintf("TACIT needs at least as many markers as dimensions: set dimensions to %d or less", sum(use)))
signature <- data.frame(cell_type = sprintf("t%04d", seq_len(nrow(m))), sig[, use, drop = FALSE] + 0)
names(signature) <- c("cell_type", codes[use])
data <- setNames(x[markers[use]], codes[use])
set.seed(1)
setwd(out)
r <- TACIT::TACIT(data, r = s$resolution, p = s$dimensions, Signature = signature)
if (nrow(r) != nrow(x)) stop(sprintf("TACIT returned %d rows for %d cells", nrow(r), nrow(x)))
i <- match(r$TACIT, signature$cell_type)
write.csv(data.frame(cell = x$cell, label = ifelse(is.na(i), "unassigned", m$type[i])), file.path(out, "labels.csv"), row.names = FALSE)
