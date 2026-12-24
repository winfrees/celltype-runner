"""The files a method reads and writes (docs/contract.md), and the checks on them."""
from __future__ import annotations

import csv
import gzip
import hashlib
import json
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
    """`cells/` (one cell per column) or `spots/` (mixtures of cells)."""
    found = [inp / k for k in ("cells", "spots") if (inp / k).is_dir()]
    if len(found) != 1:
        raise ContractError(f"{inp} needs one folder of data: cells/ or spots/")
    return found[0]


def check_input(inp: Path) -> dict:
    d = data_folder(inp)
    for name in ("matrix.mtx.gz", "genes.tsv", "barcodes.tsv"):
        if not (d / name).exists():
            raise ContractError(f"{d.name}/{name} is missing")
    genes, cells = lines(d / "genes.tsv"), lines(d / "barcodes.tsv")
    _sizes(d, genes, cells)
    if len(set(cells)) != len(cells):
        raise ContractError(f"{d.name}/barcodes.tsv has repeated names")
    return {"unit": d.name, "cells": cells, "genes": genes}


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
    """One SHA-256 for a folder's files: names and contents."""
    h = hashlib.sha256()
    for p in sorted(x for x in folder.rglob("*") if x.is_file()):
        h.update(p.relative_to(folder).as_posix().encode() + b"\0")
        with open(p, "rb") as f:
            h.update(hashlib.file_digest(f, "sha256").digest() if hasattr(hashlib, "file_digest") else hashlib.sha256(f.read()).digest())
    return h.hexdigest()


def write_json(path: Path, value) -> None:
    path.write_text(json.dumps(value, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
