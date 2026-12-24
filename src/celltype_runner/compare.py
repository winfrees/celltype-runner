"""Compares labels with known types: how many cells of each type were found, and how many labels are right."""
from __future__ import annotations

import csv
from collections import Counter
from pathlib import Path

from .contract import UNASSIGNED, ContractError, rows


def read_names(path: Path) -> dict[str, str]:
    """A table with the columns `name` and `type`: the type each name is counted as. Names of several
    sources can be listed together, so two sets of names, or fine and coarse types, can be compared."""
    head, body = rows(path)
    if not {"name", "type"} <= set(head):
        raise ContractError("the names table needs the columns name and type")
    n, t = head.index("name"), head.index("type")
    out: dict[str, str] = {}
    for r in body:
        name, kind = r[n].strip(), r[t].strip()
        if not name or not kind:
            raise ContractError("the names table has a row without a name or a type")
        if out.setdefault(name, kind) != kind:
            raise ContractError(f"the names table gives {name!r} two types")
    return out


def _column(path: Path, column: str) -> tuple[dict[str, str], dict[str, str]]:
    head, body = rows(path)
    if not {"cell", column} <= set(head):
        raise ContractError(f"{path.name} needs the columns cell and {column}")
    c, v, s = head.index("cell"), head.index(column), head.index("sample") if "sample" in head else None
    values = {r[c]: r[v] for r in body}
    if len(values) != len(body):
        raise ContractError(f"{path.name} lists a cell twice")
    return values, {r[c]: r[s] for r in body} if s is not None else {}


def compare(labels: Path, known: Path, names: Path | None = None) -> dict:
    """`labels`: a run's labels.csv. `known`: a table with `cell` and `type` (and `sample`), such as one
    for `trees`. Only cells in both are used. Cells whose known type is `unassigned` are counted, not
    scored: nobody knows what they are."""
    given, _ = _column(labels, "label")
    truth, sample = _column(known, "type")
    shared = [c for c in truth if c in given]
    if not shared:
        raise ContractError("no cell is in both tables; the names in the column cell must be the same")
    if names is not None:
        as_type = read_names(names)
        used = {given[c] for c in shared} | {truth[c] for c in shared}
        lost = sorted(used - set(as_type) - set(as_type.values()) - {UNASSIGNED})
        if lost:
            raise ContractError(f"the names table does not have: {', '.join(lost)}")
    else:
        as_type = {}
    counts: Counter = Counter()
    unknown = 0
    for c in shared:
        t = as_type.get(truth[c], truth[c])
        if t == UNASSIGNED:
            unknown += 1
            continue
        counts[sample.get(c, "all"), t, as_type.get(given[c], given[c])] += 1
    table = []
    samples = sorted({s for s, _, _ in counts})
    for s in ["all", *[x for x in samples if x != "all" and len(samples) > 1]]:
        part: Counter = Counter()
        for (x, t, g), n in counts.items():
            if s in ("all", x):
                part[t, g] += n
        for t in sorted({k for pair in part for k in pair} - {UNASSIGNED}):
            both = part[t, t]
            has = sum(n for (a, _), n in part.items() if a == t)
            got = sum(n for (_, b), n in part.items() if b == t)
            table.append({"sample": s, "type": t, "known": has, "given": got, "both": both,
                          "recall": round(both / has, 4) if has else "", "precision": round(both / got, 4) if got else ""})
    return {"cells": sum(counts.values()), "known_unassigned": unknown, "not_in_labels": len(truth) - len(shared),
            "table": table, "confusion": [{"sample": s, "known": t, "given": g, "cells": n}
                                          for (s, t, g), n in sorted(counts.items())]}


def write(result: dict, out: Path) -> None:
    out.mkdir(parents=True, exist_ok=True)
    for name, key, head in (("types.csv", "table", ["sample", "type", "known", "given", "both", "recall", "precision"]),
                            ("confusion.csv", "confusion", ["sample", "known", "given", "cells"])):
        with open(out / name, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, head)
            w.writeheader()
            w.writerows(result[key])
