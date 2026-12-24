"""The files a method reads and writes (docs/contract.md), and the checks on them."""
from __future__ import annotations

import csv
import gzip
import hashlib
import json
import math
from pathlib import Path

UNASSIGNED = "unassigned"


class ContractError(ValueError):
    """Files that do not follow docs/contract.md."""


def lines(path: Path) -> list[str]:
    return path.read_text(encoding="utf-8").splitlines()


def rows(path: Path) -> tuple[list[str], list[list[str]]]:
    with open(path, newline="", encoding="utf-8") as f:
        r = list(csv.reader(f))
    if not r:
        raise ContractError(f"{path.name} is empty")
    return r[0], r[1:]


def shape(folder: Path) -> tuple[int, int]:
    """(genes, cells) from a matrix's header."""
    with gzip.open(folder / "matrix.mtx.gz", "rt") as f:
        first = f.readline()
        if not first.startswith("%%MatrixMarket matrix coordinate"):
            raise ContractError(f"{folder.name}/matrix.mtx.gz is not a sparse MatrixMarket file")
        for line in f:
            if not line.startswith("%"):
                g, c, _ = map(int, line.split())
                return g, c
    raise ContractError(f"{folder.name}/matrix.mtx.gz has no size line")


def data_folder(inp: Path) -> Path:
    """`cells/` (one cell per column), `spots/` (mixtures of cells) or `proteins/` (one cell per row)."""
    found = [inp / k for k in ("cells", "spots", "proteins") if (inp / k).is_dir()]
    if len(found) != 1:
        raise ContractError(f"{inp} needs one folder of data: cells/, spots/ or proteins/")
    return found[0]


def check_input(inp: Path) -> dict:
    d = data_folder(inp)
    if d.name == "proteins":
        return _check_proteins(d)
    for name in ("matrix.mtx.gz", "genes.tsv", "barcodes.tsv"):
        if not (d / name).exists():
            raise ContractError(f"{d.name}/{name} is missing")
    genes, cells = lines(d / "genes.tsv"), lines(d / "barcodes.tsv")
    _sizes(d, genes, cells)
    if len(set(cells)) != len(cells):
        raise ContractError(f"{d.name}/barcodes.tsv has repeated names")
    return {"unit": d.name, "cells": cells, "genes": genes}


def _check_proteins(d: Path) -> dict:
    if not (d / "intensities.csv").exists():
        raise ContractError("proteins/intensities.csv is missing")
    head, body = rows(d / "intensities.csv")
    if head[0] != "cell" or len(head) < 2:
        raise ContractError("intensities.csv must start with the column cell, then one column per marker")
    if len(set(head)) != len(head):
        raise ContractError("intensities.csv names a marker twice")
    cells = [r[0] for r in body]
    if len(set(cells)) != len(cells):
        raise ContractError("intensities.csv has repeated cells")
    for r in body:
        try:
            ok = len(r) == len(head) and all(math.isfinite(float(v)) for v in r[1:])
        except ValueError:
            ok = False
        if not ok:
            raise ContractError(f"intensities.csv: cell {r[0]!r} has a missing value or one that is not a number")
    if (d / "positions.csv").exists():
        h, b = rows(d / "positions.csv")
        if h[:3] != ["cell", "x_um", "y_um"] or [r[0] for r in b] != cells:
            raise ContractError("positions.csv needs the columns cell, x_um and y_um, with the cells in the same order")
    return {"unit": "proteins", "cells": cells, "genes": head[1:], "positions": (d / "positions.csv").exists()}


def check_markers(path: Path, measured: list[str]) -> dict:
    """A marker table: `type`, `parent` (blank at the top level), then one column per marker with
    1 (expected), 0 (expected absent) or blank (says nothing)."""
    head, body = rows(path)
    if head[:2] != ["type", "parent"] or len(head) < 3:
        raise ContractError("the marker table must start with the columns type and parent, then the markers")
    missing = [m for m in head[2:] if m not in measured]
    if missing:
        raise ContractError(f"markers that are not in the data: {', '.join(missing)}")
    if len(set(head)) != len(head):
        raise ContractError("the marker table names a marker twice")
    types = [r[0] for r in body]
    if len(set(types)) != len(types) or any(not t.strip() for t in types) or UNASSIGNED in types:
        raise ContractError(f"each type needs its own name, and none may be {UNASSIGNED!r}")
    parent = {r[0]: r[1] for r in body}
    for r in body:
        if len(r) != len(head) or any(v not in ("", "0", "1") for v in r[2:]):
            raise ContractError(f"{r[0]}: marker values are 1, 0 or blank")
        if "1" not in r[2:]:
            raise ContractError(f"{r[0]}: a type needs at least one marker with the value 1")
        seen, t = set(), r[0]
        while t:
            if t in seen or t not in parent:
                raise ContractError(f"{r[0]}: its parents do not lead to a top-level type in the table")
            seen.add(t)
            t = parent[t]
    return {"types": sorted(types), "markers": head[2:]}


def check_labelled(path: Path, measured: list[str]) -> dict:
    """A table of labelled cells: `cell`, `type`, `sample`, then one column per marker. Cells of the type
    `unassigned` are examples of what should be left without a type."""
    head, body = rows(path)
    if head[:3] != ["cell", "type", "sample"] or len(head) < 4:
        raise ContractError("the labelled cells must start with the columns cell, type and sample, then the markers")
    if len(set(head)) != len(head):
        raise ContractError("the labelled cells name a marker twice")
    missing = [m for m in head[3:] if m not in measured]
    if missing:
        raise ContractError(f"markers that are not in the data: {', '.join(missing)}")
    for r in body:
        try:
            ok = len(r) == len(head) and r[1].strip() and r[2].strip() and all(math.isfinite(float(v)) for v in r[3:])
        except ValueError:
            ok = False
        if not ok:
            raise ContractError(f"labelled cell {r[0] if r else ''!r} needs a type, a sample and a number for every marker")
    types = {r[1] for r in body}
    if len(types) < 2:
        raise ContractError("the labelled cells need at least two types")
    return {"types": sorted(types - {UNASSIGNED}), "markers": head[3:]}


def check_reference(ref: Path) -> dict:
    d = ref / "cells"
    for name in ("matrix.mtx.gz", "genes.tsv", "obs.csv"):
        if not (d / name).exists():
            raise ContractError(f"the reference has no cells/{name}")
    head, body = rows(d / "obs.csv")
    if not {"cell", "type"} <= set(head):
        raise ContractError("the reference's obs.csv needs the columns cell and type")
    types = [r[head.index("type")] for r in body]
    if any(not t.strip() for t in types):
        raise ContractError("some reference cells have no type")
    if UNASSIGNED in types:
        raise ContractError(f"a reference type cannot be called {UNASSIGNED!r}")
    _sizes(d, lines(d / "genes.tsv"), types)
    return {"types": sorted(set(types)), "cells": len(types)}


def _sizes(d, genes, cells):
    if shape(d) != (len(genes), len(cells)):
        raise ContractError(f"{d.name}: the matrix is {shape(d)}, but there are {len(genes)} genes and {len(cells)} cells")


def check_output(out: Path, info: dict, types: list[str]) -> dict:
    """Check a method's table. Returns a summary."""
    found = [k for k in ("labels", "proportions", "abundances") if (out / f"{k}.csv").exists()]
    if len(found) != 1:
        raise ContractError(f"the method must write one table (labels.csv, proportions.csv or abundances.csv), not {found or 'none'}")
    kind = found[0]
    head, body = rows(out / f"{kind}.csv")
    names = [r[0] for r in body]
    if len(set(names)) != len(names):
        raise ContractError(f"{kind}.csv lists a cell twice")
    unknown = set(names) - set(info["cells"])
    if unknown:
        raise ContractError(f"{kind}.csv has {len(unknown)} names that are not in the data, such as {min(unknown)!r}")
    missing = len(info["cells"]) - len(names)
    summary = {"kind": kind, "rows": len(names), "missing": missing}
    if kind == "labels":
        if head[:2] != ["cell", "label"]:
            raise ContractError("labels.csv must start with the columns cell and label")
        if missing:
            raise ContractError(f"labels.csv leaves out {missing} cells: give them the label {UNASSIGNED!r}")
        count: dict[str, int] = {}
        for r in body:
            count[r[1]] = count.get(r[1], 0) + 1
        extra = set(count) - set(types) - {UNASSIGNED}
        if extra:
            raise ContractError(f"labels that are not reference types: {', '.join(sorted(extra)[:5])}")
        return {**summary, "labels": dict(sorted(count.items(), key=lambda x: -x[1]))}
    extra = set(head[1:]) - set(types)
    if extra:
        raise ContractError(f"columns that are not reference types: {', '.join(sorted(extra)[:5])}")
    for r in body:
        v = [float(x) for x in r[1:]]
        if not all(x >= -1e-9 for x in v) or (kind == "proportions" and abs(sum(v) - 1) > 1e-3):
            raise ContractError(f"{kind}.csv: the row of {r[0]!r} is not valid (values {'below 0' if min(v) < 0 else 'do not add up to 1'})")
    return summary


def digest(folder: Path) -> str:
    """One SHA-256 for a folder's files (names and contents), or for one file."""
    h = hashlib.sha256()
    if folder.is_file():
        return hashlib.sha256(folder.read_bytes()).hexdigest()
    for p in sorted(x for x in folder.rglob("*") if x.is_file()):
        h.update(p.relative_to(folder).as_posix().encode() + b"\0")
        with open(p, "rb") as f:
            h.update(hashlib.file_digest(f, "sha256").digest() if hasattr(hashlib, "file_digest") else hashlib.sha256(f.read()).digest())
    return h.hexdigest()


def write_json(path: Path, value) -> None:
    path.write_text(json.dumps(value, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
