# RCTD through the R package spacexr. See docs/contract.md for the files.
# spots/: full mode, proportions.csv. cells/: doublet mode, labels.csv.
suppressPackageStartupMessages({ library(Matrix); library(jsonlite); library(spacexr) })
args <- commandArgs(trailingOnly = TRUE)
if (identical(args, "--versions")) {
  cat(toJSON(list(R = as.character(getRversion()), spacexr = as.character(packageVersion("spacexr")),
                  Matrix = as.character(packageVersion("Matrix"))), auto_unbox = TRUE), "\n")
  quit(save = "no")
}
inp <- args[[1]]; out <- args[[2]]; ref <- file.path(args[[3]], "cells")
s <- fromJSON(file.path(out, "settings.json"))
unit <- if (dir.exists(file.path(inp, "spots"))) "spots" else "cells"
d <- file.path(inp, unit)
mex <- function(folder, names) {
  m <- as(readMM(gzfile(file.path(folder, "matrix.mtx.gz"))), "CsparseMatrix")
  g <- readLines(file.path(folder, "genes.tsv"))
  dimnames(m) <- list(g, names)
  m <- m[!duplicated(g), , drop = FALSE]
  m@x <- round(m@x)
  m
}
set.seed(1)
cells <- readLines(file.path(d, "barcodes.tsv"))
x <- mex(d, cells)
obs <- read.csv(file.path(ref, "obs.csv"), check.names = FALSE, colClasses = "character")
r <- mex(ref, make.unique(obs$cell))
types <- sort(unique(obs$type))
code <- sprintf("t%04d", match(obs$type, types))          # spacexr does not accept "/" in names
names(code) <- colnames(r)
decode <- function(v) types[as.integer(sub("^t", "", as.character(v)))]
enough <- names(which(table(code) >= s$cell_min_instance))
if (length(enough) < 2) stop("fewer than two reference types have enough cells")
left <- setdiff(unique(code), enough)
if (length(left)) message("left out, too few reference cells: ", paste(decode(left), collapse = ", "))
use <- code %in% enough
r <- r[, use, drop = FALSE]
reference <- Reference(r, factor(code[use]), nUMI = colSums(r), n_max_cells = s$max_type_cells, min_UMI = 0)
pos <- file.path(d, "positions.csv")
if (file.exists(pos)) {
  p <- read.csv(pos, check.names = FALSE, colClasses = c(barcode = "character"))
  xy <- data.frame(x = p$x_um, y = p$y_um, row.names = p$barcode)[cells, ]
} else {
  xy <- data.frame(x = seq_along(cells), y = 0, row.names = cells)   # RCTD does not use positions to fit
}
puck <- SpatialRNA(xy, x, nUMI = colSums(x))
rctd <- create.RCTD(puck, reference, max_cores = as.integer(s$cores), CELL_MIN_INSTANCE = as.integer(s$cell_min_instance),
                    UMI_min = s$umi_min, counts_MIN = min(10, s$umi_min))
rctd <- run.RCTD(rctd, doublet_mode = if (unit == "spots") "full" else "doublet")
if (unit == "spots") {
  w <- as.matrix(normalize_weights(rctd@results$weights))
  w[w < 0] <- 0
  w <- w / rowSums(w)
  t <- data.frame(barcode = rownames(w), w, check.names = FALSE)
  names(t) <- c("barcode", decode(colnames(w)))
  write.csv(t, file.path(out, "proportions.csv"), row.names = FALSE)
} else {
  q <- rctd@results$results_df
  i <- match(cells, rownames(q))
  class <- as.character(q$spot_class)[i]
  first <- decode(q$first_type)[i]
  w <- rctd@results$weights_doublet[i, 1]
  t <- data.frame(cell = cells, label = ifelse(is.na(class) | class == "reject", "unassigned", first), best_label = first,
                  class = class, second_label = ifelse(class %in% c("doublet_certain", "doublet_uncertain"), decode(q$second_type)[i], NA),
                  first_weight = w)
  write.csv(t, file.path(out, "labels.csv"), row.names = FALSE, na = "")
}
