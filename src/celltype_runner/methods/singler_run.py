"""SingleR through its Python package. See docs/contract.md for the files."""
import json
import sys
from importlib.metadata import version
from pathlib import Path

if sys.argv[1:] == ["--versions"]:
    import singler  # noqa: F401  (fails here if it is not installed)
    print(json.dumps({p: version(p) for p in ("singler", "scranpy", "numpy", "scipy")}))
    sys.exit()

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp
import singler

inp, out, ref = map(Path, sys.argv[1:4])
s = json.loads((out / "settings.json").read_text(encoding="utf-8"))


def read(d, names):
    m = sp.csr_matrix(scipy.io.mmread(d / "matrix.mtx.gz"), dtype=np.float64)
    genes = (d / "genes.tsv").read_text(encoding="utf-8").splitlines()
    first = pd.Series(range(len(genes)), index=genes).groupby(level=0, sort=False).first()
    return m[first.to_numpy()], list(first.index), names


def lognorm(m):
    m = sp.csc_matrix(m)
    size = np.asarray(m.sum(0)).ravel()
    size = np.where(size > 0, size, 1) / max(size[size > 0].mean(), 1e-9)
    m.data = np.log2(m.data / np.repeat(size, np.diff(m.indptr)) + 1)
    return m


cells = (inp / "cells" / "barcodes.tsv").read_text(encoding="utf-8").splitlines()
obs = pd.read_csv(ref / "cells" / "obs.csv", dtype=str, keep_default_na=False)
test, tg, _ = read(inp / "cells", cells)
rm, rg, _ = read(ref / "cells", None)
both = set(tg) & set(rg)
if len(both) < 20:
    sys.exit(f"only {len(both)} genes are in both the data and the reference")
print(f"{len(cells)} cells, {rm.shape[1]} reference cells, {obs['type'].nunique()} types, {len(both)} shared genes")
rm, types, threads = lognorm(rm), obs["type"].to_numpy(), int(s["threads"])
if s["aggregate"]:
    # One type at a time: singler 0.5.0 fails on a type with fewer cells than its 20 components.
    parts = []
    for t in dict.fromkeys(types):
        i = np.flatnonzero(types == t)
        a = singler.aggregate_reference(rm[:, i], [t] * len(i), rg, rank=max(1, min(20, len(i) - 1)), num_threads=threads)
        parts.append((t, np.asarray(a.assay(0))))
    rm = np.concatenate([a for _, a in parts], axis=1)
    types = np.array([t for t, a in parts for _ in range(a.shape[1])], dtype=object)
    print(f"reference summarised to {rm.shape[1]} profiles")
r = singler.annotate_single(lognorm(test), rm, list(types), test_features=tg, ref_features=rg, num_threads=threads)
label = np.array(list(r.column("best")), dtype=object)
scores = r.column("scores")
S = np.column_stack([np.asarray(scores.column(c), float) for c in scores.column_names])
best = np.array([S[i, list(scores.column_names).index(x)] for i, x in enumerate(label)])
above = best - np.median(S, 1)
empty = np.asarray(test.sum(0)).ravel() == 0
keep = ~empty
if s["prune"]:                      # the default rule of SingleR's pruneScores
    for t in set(label):
        i = label == t
        med = np.median(above[i])
        keep[i] &= above[i] >= med - 3 * 1.4826 * np.median(np.abs(above[i] - med))
pd.DataFrame({"cell": cells, "label": np.where(keep, label, "unassigned"), "best_label": label, "score": best,
              "score_above_median": above, "margin": np.asarray(r.column("delta"), float)}).to_csv(out / "labels.csv", index=False)
