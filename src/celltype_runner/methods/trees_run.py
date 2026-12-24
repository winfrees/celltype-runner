"""Learns types from labelled cells, and gives them to new ones. See docs/contract.md for the files."""
import json
import sys
from importlib.metadata import version
from pathlib import Path

if sys.argv[1:] == ["--versions"]:
    import sklearn  # noqa: F401  (fails here if it is not installed)
    print(json.dumps({p: version(p) for p in ("scikit-learn", "numpy", "pandas")}))
    sys.exit()

import numpy as np
import pandas as pd
from sklearn.ensemble import HistGradientBoostingClassifier

inp, out, guide = map(Path, sys.argv[1:4])
s = json.loads((out / "settings.json").read_text(encoding="utf-8"))
text = {"cell": str, "type": str, "sample": str}
known = pd.read_csv(guide, dtype=text, keep_default_na=False)
data = pd.read_csv(inp / "proteins" / "intensities.csv", dtype=text, keep_default_na=False)
markers = [c for c in known.columns if c not in text]


def scaled(x):
    if not s["scale"]:
        return x
    sd = x.std(0)
    return (x - x.mean(0)) / np.where(sd > 0, sd, 1)


def train(use):
    """Trains on some of the samples, with at most max_sample_cells from each."""
    rng, rows = np.random.default_rng(0), []
    for name in use:
        i = np.flatnonzero(sample == name)
        rows.append(np.sort(rng.choice(i, min(len(i), int(s["max_sample_cells"])), replace=False)))
    rows = np.concatenate(rows)
    return HistGradientBoostingClassifier(max_iter=int(s["rounds"]), random_state=0).fit(X[rows], types[rows])


def best(model, x):
    p = model.predict_proba(x)
    order = np.argsort(-p, axis=1, kind="stable")
    top = p[np.arange(len(p)), order[:, 0]]
    first = model.classes_[order[:, 0]]
    return np.where(top < s["min_score"], "unassigned", first), first, model.classes_[order[:, 1]], top


types, sample = known["type"].to_numpy(object), known["sample"].to_numpy(object)
names, X = list(dict.fromkeys(sample)), known[markers].to_numpy(float)
for name in names:
    X[sample == name] = scaled(X[sample == name])
print(f"{len(data)} cells, {len(known)} labelled cells from {len(names)} samples, {len(set(types))} types, {len(markers)} markers")
if s["check"]:
    if len(names) < 2:
        sys.exit("check needs labelled cells from two samples or more")
    found = []
    for name in names:
        i = sample == name
        label = best(train([n for n in names if n != name]), X[i])[0]
        found.append(pd.DataFrame({"sample": name, "type": types[i], "label": label}))
        print(f"left out {name}: {(label == types[i]).mean():.3f} of {i.sum()} cells get their own label")
    pd.concat(found).value_counts(sort=False).rename("cells").reset_index().to_csv(out / "held_out.csv", index=False)
label, first, second, score = best(train(names), scaled(data[markers].to_numpy(float)))
pd.DataFrame({"cell": data["cell"], "label": label, "best_label": first, "second_label": second, "score": score.round(4)}
             ).to_csv(out / "labels.csv", index=False)
