# celltype-runner

Runs cell typing methods written in R or Python. Each method has its own environment, and all of them read and write the same files. MetaAnalysis and IBIF napari can use it without installing R or the methods' packages.

| Method | For | Gives | Licence of the method |
|---|---|---|---|
| `singler` | Cells | A label per cell | MIT |
| `rctd` | Spots, or segmented cells | Proportions per spot, or a label per cell | GPL-3 |
| `rctd_py` | The same, through RCTD's Python version | The same | GPL-3 |
| `celesta` | Protein images: marker intensities and positions | A label per cell | Apache-2.0 or later |
| `tacit` | Protein images: marker intensities | A label per cell | Apache-2.0 or later |
| `trees` | Protein images: marker intensities | A label per cell | BSD-3-Clause (scikit-learn) |

The first three compare cells with a labelled reference. `celesta` and `tacit` use a table of which markers each type has. `trees` learns from cells that already have a type, such as those published with a paper.

```
pip install "git+https://github.com/winfrees/celltype-runner"
celltype-runner install singler          # needs conda, mamba or micromamba
celltype-runner run singler --input my-cells --reference my-reference --output result
celltype-runner run celesta --input my-image --markers my-markers.csv --output result
celltype-runner run trees --input my-image --labelled known-cells.csv --output result
```

`celltype-runner list` shows each method's settings, given with `--set name=value` or `--settings file.json`. To use an environment you already have, pass `--env` with its folder or conda name, or list it in `~/.config/celltype-runner.json`:

```json
{"environments": {"rctd": "/shared/envs/rctd"}}
```

## What a run gives

- `labels.csv` or `proportions.csv`. The format is in [docs/contract.md](docs/contract.md).
- `run.json`: the method, package versions, settings, time, and a SHA-256 of the data and of the reference, marker table or labelled cells.
- `log.txt`: what the method printed.

A result is refused if it leaves cells out, names cells or types that do not exist, or has proportions that do not add up to 1. A cell a method will not label is `unassigned`.

## Compare with known types

`celltype-runner compare result/labels.csv known.csv --output comparison` counts, for each type and sample, how many cells were found (recall) and how many labels are right (precision). `known.csv` needs the columns `cell` and `type`, and can have `sample`; a table for `trees` works. If the two tables use different names, or one has broader types, give `--names names.csv` with the columns `name` and `type`: the type that each name counts as.

On a computer that is busy with other work, set `OMP_NUM_THREADS=1` for `trees`: its threads otherwise wait for each other, and a run of seconds can take many minutes.

Do not compare a result with the cells the method learned from. For `trees`, `--set check=true` types each labelled sample with a model that did not see it.

## Labelled kidney cells

`Rscript examples/kidney_codex_labels.R kidney-codex-labelled.csv` downloads 169,802 published kidney CODEX cells with 17 markers (Zenodo, CC-BY-4.0) and writes them as a table for `trees`.

## How well the methods work

[docs/checks.md](docs/checks.md) has results on real data, and what to watch for.

## Adding a method

Add three files to `src/celltype_runner/methods`: a `.json` description, a `.yml` environment, and a script that follows [docs/contract.md](docs/contract.md). The tests then cover it.

## Tests

`pip install -e ".[test]" && pytest`. Tests of a real method run when its environment is given, such as `CELLTYPE_RUNNER_SINGLER_ENV=/path/to/env`.

Licence: GPL-3.0-or-later, because its RCTD scripts use GPL-3 packages. Programs that only start it as a separate command keep their own licence.
