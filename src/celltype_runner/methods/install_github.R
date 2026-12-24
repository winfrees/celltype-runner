# Install an R package that is only on GitHub, at a fixed commit: install_github.R OWNER/NAME COMMIT [EXPORT ...]
# The exports named are dropped from its NAMESPACE, for a package that lists functions it no longer has.
a <- commandArgs(trailingOnly = TRUE)
d <- tempfile(); dir.create(d)
f <- file.path(d, "package.tar.gz")
download.file(sprintf("https://github.com/%s/archive/%s.tar.gz", a[1], a[2]), f, mode = "wb")
top <- file.path(d, sub("/.*", "", untar(f, list = TRUE)[1]))
untar(f, exdir = d)
if (length(a) > 2) {
  n <- file.path(top, "NAMESPACE")
  x <- readLines(n)
  writeLines(x[!x %in% sprintf("export(%s)", a[-(1:2)])], n)
}
name <- read.dcf(file.path(top, "DESCRIPTION"))[1, "Package"]
install.packages(top, repos = NULL, type = "source")
if (!requireNamespace(name, quietly = TRUE)) quit(status = 1)
