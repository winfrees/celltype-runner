# CELESTA. See docs/contract.md for the files.
suppressPackageStartupMessages({ library(jsonlite); library(zeallot); library(Rmixmod); library(spdep); library(CELESTA) })
args <- commandArgs(trailingOnly = TRUE)
if (identical(args, "--versions")) {
  v <- function(p) as.character(packageVersion(p))
  cat(toJSON(list(R = as.character(getRversion()), CELESTA = v("CELESTA"), Rmixmod = v("Rmixmod"), spdep = v("spdep")),
             auto_unbox = TRUE), "\n")
  quit(save = "no")
}
inp <- file.path(args[[1]], "proteins"); out <- args[[2]]
s <- fromJSON(file.path(out, "settings.json"))
x <- read.csv(file.path(inp, "intensities.csv"), check.names = FALSE, colClasses = c(cell = "character"))
p <- read.csv(file.path(inp, "positions.csv"), check.names = FALSE, colClasses = c(cell = "character"))
m <- read.csv(args[[3]], check.names = FALSE, colClasses = "character", na.strings = NULL)
markers <- names(m)[-(1:2)]
codes <- sprintf("m%03d", seq_along(markers))

# CELESTA's lineage column: level_parent_number
level <- function(t) if (t == "") 0 else 1 + level(m$parent[match(t, m$type)])
round <- vapply(m$type, level, 0)
parent <- ifelse(m$parent == "", 0, match(m$parent, m$type))
info <- data.frame(type = sprintf("t%04d", seq_len(nrow(m))), Lineage_level = sprintf("%d_%d_%d", as.integer(round), as.integer(parent), seq_len(nrow(m))))
v <- as.data.frame(lapply(m[markers], function(a) suppressWarnings(as.numeric(a))))
names(v) <- codes
info <- cbind(info, v)
data <- cbind(data.frame(X = p$x_um, Y = p$y_um), setNames(x[markers], codes))

# Rmixmod takes its seed from the clock and ignores set.seed(), so results would change between runs
mixmodCluster <- function(...) Rmixmod::mixmodCluster(..., seed = 1)     # CELESTA finds this one first
set.seed(1)
setwd(out)
o <- CreateCelestaObject("celesta", info, data, transform_type = as.integer(isTRUE(s$transform)),
                         number_of_neighbors = s$neighbours, bandwidth = s$bandwidth)
if (is.null(o)) stop("CELESTA needs more than 10 cells")
# one value for all types, or a value per type by name (types left out get CELESTA's default)
k <- function(name, default) {
  a <- s[[name]]
  if (length(a) == 1 && is.null(names(a))) return(rep(a, nrow(m)))
  if (length(setdiff(names(a), m$type))) stop(name, " names types that are not in the marker table: ", paste(setdiff(names(a), m$type), collapse = ", "))
  v <- setNames(rep(default, nrow(m)), m$type)
  v[names(a)] <- unlist(a)
  unname(v)
}
o <- AssignCells(o, max_iteration = s$max_iteration, bandwidth = s$bandwidth, save_result = FALSE,
                 high_expression_threshold_anchor = k("high_anchor", 0.7), low_expression_threshold_anchor = k("low_anchor", 0.9),
                 high_expression_threshold_index = k("high_index", 0.5), low_expression_threshold_index = k("low_index", 1))

# The final type is read from the levels here. CELESTA's own summary compares each cell with the
# list of parents position by position, which loses subtypes when a level has several parents.
a <- as.matrix(o@current_cell_type_assignment)
final <- integer(nrow(a))
for (r in seq_len(ncol(a))) {
  n <- as.integer(a[, r])
  n[is.na(n)] <- 0L
  take <- n > 0 & c(0L, parent)[n + 1L] == final
  final[take] <- n[take]
}
anchor <- as.matrix(o@anchor_cell_type_assignment)
clear <- vapply(seq_along(final), function(i) final[i] > 0 && anchor[i, round[final[i]]] == final[i], NA)
label <- ifelse(final > 0, m$type[pmax(final, 1L)], "unassigned")
write.csv(data.frame(cell = x$cell, label = label, clear_example = clear), file.path(out, "labels.csv"), row.names = FALSE)
