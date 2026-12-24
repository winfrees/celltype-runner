# Files a method reads and writes

A method's script is started as `script INPUT OUTPUT REFERENCE`. With the single argument `--versions` it prints its packages' versions as one line of JSON, or fails if they are not installed.

## Input

A folder with either `cells/` (one cell per column) or `spots/` (each a mixture of cells):

| File | Contents |
|---|---|
| `matrix.mtx.gz` | Counts, genes × cells, sparse MatrixMarket |
| `genes.tsv` | One gene symbol per line |
| `barcodes.tsv` | One cell or spot name per line, without repeats |
| `positions.csv` | Optional: `barcode`, `x_um`, `y_um` |

`job.json` beside that folder may hold `settings`. Settings given on the command line win.

## Reference

`cells/` with `matrix.mtx.gz` and `genes.tsv` as above, and `obs.csv` with one row per cell: `cell`, `type`, and any others such as `donor`.

Both are the layouts MetaAnalysis already writes for deconvolution, so its `command` setting can start this program.

## Output

The runner puts the chosen settings in `OUTPUT/settings.json` before it starts the script. The script writes one table:

| File | Columns |
|---|---|
| `labels.csv` | `cell`, `label` (a reference type or `unassigned`), then any the method adds. Every cell is listed |
| `proportions.csv` | `barcode`, then one per type. Rows add up to 1. Spots a method leaves out are not listed |
| `abundances.csv` | As proportions, but estimated numbers of cells |

Columns the present methods add to `labels.csv`:

| Method | Columns |
|---|---|
| `singler` | `best_label` before pruning, `score`, `score_above_median` (used for pruning), `margin` over the next label |
| `rctd`, `rctd_py` | `best_label`, `class` (singlet, doublet_certain, doublet_uncertain, reject), `second_label`, `first_weight` |

These are not probabilities, and they cannot be compared between methods.
