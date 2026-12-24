"""RCTD through its Python version, rctd-py. See docs/contract.md for the files.

spots/: full mode, proportions.csv. cells/: doublet mode, labels.csv.
"""
import json
import sys
from importlib.metadata import version
from pathlib import Path

if sys.argv[1:] == ["--versions"]:
    import rctd  # noqa: F401  (fails here if it is not installed)
    print(json.dumps({p: version(p) for p in ("rctd-py", "torch", "numpy")}))
    sys.exit()

import anndata
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp
from rctd import SPOT_CLASS_NAMES, RCTDConfig, Reference, run_rctd

inp, out, ref = map(Path, sys.argv[1:4])
s = json.loads((out / "settings.json").read_text(encoding="utf-8"))
unit = "spots" if (inp / "spots").is_dir() else "cells"


def read(d, names):
    m = sp.csr_matrix(scipy.io.mmread(d / "matrix.mtx.gz"), dtype=np.float32)
    genes = pd.Index((d / "genes.tsv").read_text(encoding="utf-8").splitlines())
    keep = ~genes.duplicated()
    m = m[keep].T.tocsr()
    m.data = np.round(m.data)
    return anndata.AnnData(m, obs=pd.DataFrame(index=names), var=pd.DataFrame(index=genes[keep]))


names = (inp / unit / "barcodes.tsv").read_text(encoding="utf-8").splitlines()
x = read(inp / unit, names)
obs = pd.read_csv(ref / "cells" / "obs.csv", dtype=str, keep_default_na=False)
r = read(ref / "cells", [f"r{i}" for i in range(len(obs))])
r.obs["type"] = obs["type"].to_numpy()
reference = Reference(r, "type", cell_min=int(s["cell_min_instance"]), n_max_cells=int(s["max_type_cells"]), min_UMI=0)
config = RCTDConfig(UMI_min=int(s["umi_min"]), counts_MIN=min(10, int(s["umi_min"])), device=s["device"])
res = run_rctd(x, reference, mode="full" if unit == "spots" else "doublet", config=config)
types = [str(t) for t in res.cell_type_names]
used = np.ones(len(names), bool) if res.pixel_mask is None else np.asarray(res.pixel_mask, bool)
if unit == "spots":
    w = np.clip(np.asarray(res.weights, float), 0, None)
    t = pd.DataFrame(w / w.sum(1, keepdims=True), columns=types)
    t.insert(0, "barcode", np.array(names, dtype=object)[used])
    t.to_csv(out / "proportions.csv", index=False)
else:
    pick = np.array(types, dtype=object)
    kind = np.array(SPOT_CLASS_NAMES, dtype=object)[np.asarray(res.spot_class, int)]
    first, second = pick[np.asarray(res.first_type, int)], pick[np.asarray(res.second_type, int)]
    t = pd.DataFrame({"label": np.where(kind == "reject", "unassigned", first), "best_label": first, "class": kind,
                      "second_label": np.where(np.char.startswith(kind.astype(str), "doublet"), second, None),
                      "first_weight": np.asarray(res.weights_doublet, float)[:, 0]}, index=np.array(names, dtype=object)[used])
    t = t.reindex(names)
    t["label"] = t["label"].fillna("unassigned")
    t.rename_axis("cell").reset_index().to_csv(out / "labels.csv", index=False)
