# Files a method reads and writes

A method's script is started as `script INPUT OUTPUT GUIDE`, where GUIDE is a reference folder, a marker table or a table of labelled cells, as the method's `needs` says. With the single argument `--versions` it prints its packages' versions as one line of JSON, or fails if they are not installed.

## Input

A folder with one of `cells/`, `spots/` or `proteins/`.

`cells/` (one cell per column) and `spots/` (each a mixture of cells) hold:

| File | Contents |
|---|---|
| `matrix.mtx.gz` | Counts, genes × cells, sparse MatrixMarket |
| `genes.tsv` | One gene symbol per line |
| `barcodes.tsv` | One cell or spot name per line, without repeats |
| `positions.csv` | Optional: `barcode`, `x_um`, `y_um` |

`proteins/` holds:

| File | Contents |
|---|---|
| `intensities.csv` | `cell`, then one column per marker. One row per cell, without missing values |
| `positions.csv` | `cell`, `x_um`, `y_um`, with the cells in the same order. Needed by `celesta` |

`job.json` beside that folder may hold `settings`. Settings given on the command line win.

## Reference

`cells/` with `matrix.mtx.gz` and `genes.tsv` as above, and `obs.csv` with one row per cell: `cell`, `type`, and any others such as `donor`.

Both are the layouts MetaAnalysis already writes for deconvolution, so its `command` setting can start this program.

## Marker table

A `.csv` file: `type`, `parent`, then one column per marker.

```
type,parent,CD45,CD3,CD4,CD31
endothelium,,0,0,0,1
immune,,1,,,0
T cell,immune,,1,,0
CD4 T cell,T cell,,,1,0
```

- **1**: the type has the marker. **0**: it does not. **Empty**: the table says nothing.
- `parent` is the type that this one is a kind of. A subtype does not repeat its parent's markers.
- Every type needs at least one 1.

The two methods read it differently. CELESTA works level by level and uses the zeros. TACIT uses only the ones, with a subtype's taken to include its parent's, so it cannot tell apart two types with the same ones.

## Labelled cells

A `.csv` file with one row per cell: `cell`, `type`, `sample`, then one column per marker, without missing values. Markers have the names used in the data, and the data must have all of them.

- `sample` is the image or section the cell comes from. `trees` scales each sample by itself, so that samples and data in other units can be compared.
- Cells with the type `unassigned` are examples of what should be left without a type. There may be none.
- A cell's name need not be unique.

## Output

The runner puts the chosen settings in `OUTPUT/settings.json` before it starts the script. The script writes one table:

| File | Columns |
|---|---|
| `labels.csv` | `cell`, `label` (a type of the guide, or `unassigned`), then any the method adds. Every cell is listed |
| `proportions.csv` | `barcode`, then one per type. Rows add up to 1. Spots a method leaves out are not listed |
| `abundances.csv` | As proportions, but estimated numbers of cells |

Columns the present methods add to `labels.csv`:

| Method | Columns |
|---|---|
| `singler` | `best_label` before pruning, `score`, `score_above_median` (used for pruning), `margin` over the next label |
| `rctd`, `rctd_py` | `best_label`, `class` (singlet, doublet_certain, doublet_uncertain, reject), `second_label`, `first_weight` |
| `celesta` | `clear_example`: the cell was a clear example of its type, not placed through its neighbours |
| `trees` | `best_label` before `min_score`, `second_label`, `score`: the model's own estimate, from 0 to 1 |

With `check=true`, `trees` also writes `held_out.csv` (`sample`, `type`, `label`, `cells`): each labelled sample typed by a model that did not see it.

These are not probabilities, and they cannot be compared between methods.
