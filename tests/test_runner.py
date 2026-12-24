"""The runner with a stand-in method, and each real method where its environment is given.

    CELLTYPE_RUNNER_SINGLER_ENV=/path/to/env pytest
"""
import csv
import gzip
import json
import os
import random
import sys

import pytest

from celltype_runner import runner
from celltype_runner.cli import main
from celltype_runner.contract import ContractError, check_input, check_labelled, check_markers, check_reference

TYPES = ["A/B", "C", "D"]
STAND_IN = '''
import json, sys
from pathlib import Path
if sys.argv[1:] == ["--versions"]:
    print(json.dumps({"stand-in": "1"})); sys.exit()
inp, out = Path(sys.argv[1]), Path(sys.argv[2])
say = json.loads((out / "settings.json").read_text())["say"]
cells = inp / "cells" / "barcodes.tsv"
names = cells.read_text().split() if cells.exists() else [
    x.split(",")[0] for x in (inp / "proteins" / "intensities.csv").read_text().splitlines()[1:]]
if say == "fail": sys.exit("something broke")
if say == "nothing": sys.exit()
if say == "short": names = names[1:]
if say == "twice": names[1] = names[0]
if say == "stranger": names[0] = "who"
if say == "proportions":
    (out / "proportions.csv").write_text("barcode,C\\n" + "".join(f"{n},0.5\\n" for n in names)); sys.exit()
(out / "labels.csv").write_text("cell,label\\n" + "".join(f"{n},{'Z' if say == 'type' else 'C'}\\n" for n in names))
'''


def mex(folder, matrix, genes):
    folder.mkdir(parents=True)
    entries = [(g + 1, c + 1, v) for c, col in enumerate(matrix) for g, v in enumerate(col) if v]
    with gzip.open(folder / "matrix.mtx.gz", "wt") as f:
        f.write(f"%%MatrixMarket matrix coordinate integer general\n{len(genes)} {len(matrix)} {len(entries)}\n")
        f.writelines(f"{g} {c} {v}\n" for g, c, v in entries)
    (folder / "genes.tsv").write_text("\n".join(genes) + "\n")


@pytest.fixture(scope="module")
def data(tmp_path_factory):
    """Three types with 60 marker genes each; 30 cells to type, and 30 even mixtures of two types."""
    d, rng = tmp_path_factory.mktemp("data"), random.Random(0)
    genes = [f"g{i}" for i in range(240)]

    def cell(t):
        return [sum(rng.random() < p for _ in range(20)) for p in (0.45 if g // 60 == t else 0.05 for g in range(240))]

    truth = [i % 3 for i in range(180)]
    mex(d / "ref" / "cells", [cell(t) for t in truth], genes)
    with open(d / "ref" / "cells" / "obs.csv", "w", newline="") as f:
        csv.writer(f).writerows([["cell", "type"], *([f"r{i}", TYPES[t]] for i, t in enumerate(truth))])
    names = [f"n{i}" for i in range(30)]
    mex(d / "c" / "cells", [cell(i % 3) for i in range(30)], genes)
    mex(d / "s" / "spots", [[a + b for a, b in zip(cell(i % 3), cell((i + 1) % 3))] for i in range(30)], genes)
    (d / "c" / "cells" / "barcodes.tsv").write_text("\n".join(names))
    (d / "s" / "spots" / "barcodes.tsv").write_text("\n".join(names))
    return d


PROTEINS = ["epi, cyto", "CD45", "CD3", "CD20", "CD31"]
MARKERS = [["type", "parent", *PROTEINS], ["Epithelium", "", 1, 0, 0, 0, 0], ["Endothelium", "", 0, 0, 0, 0, 1],
           ["Immune", "", 0, 1, "", "", 0], ["T cell", "Immune", 0, "", 1, 0, 0], ["B cell", "Immune", 0, "", 0, 1, 0]]
KINDS = {"Epithelium": [0], "Endothelium": [4], "T cell": [1, 2], "B cell": [1, 3]}


@pytest.fixture(scope="module")
def proteins(tmp_path_factory):
    """600 cells of four types in stripes, with clear stains; T and B cells are subtypes of Immune."""
    d, rng = tmp_path_factory.mktemp("proteins"), random.Random(0)
    truth = [list(KINDS)[i // 150] for i in range(600)]
    (d / "in" / "proteins").mkdir(parents=True)
    w = {n: csv.writer(open(d / "in" / "proteins" / f"{n}.csv", "w", newline="")) for n in ("intensities", "positions")}
    w["intensities"].writerow(["cell", *PROTEINS])
    w["positions"].writerow(["cell", "x_um", "y_um"])
    for i, t in enumerate(truth):
        w["intensities"].writerow([f"p{i}", *[max(0, rng.gauss(120, 15) if j in KINDS[t] else rng.gauss(8, 3)) for j in range(5)]])
        w["positions"].writerow([f"p{i}", (i % 25) * 10 + rng.random(), (i // 25) * 10 + rng.random()])
    del w                                                          # closes the files
    table(d / "markers.csv", MARKERS)
    return d, truth


def table(path, rows):
    with open(path, "w", newline="") as f:
        csv.writer(f).writerows(rows)
    return path


@pytest.fixture
def stand_in(tmp_path, monkeypatch):
    m = tmp_path / "methods"
    m.mkdir()
    (m / "s.py").write_text(STAND_IN)
    (m / "s.json").write_text(json.dumps({"title": "Stand-in", "language": "Python", "licence": "none", "script": "s.py",
                                          "units": ["cells"], "settings": {"say": {"default": "ok", "help": ""}}}))
    monkeypatch.setattr(runner, "METHODS", m)
    monkeypatch.setattr(runner, "environment", lambda name, given=None: ["env", f"PATH={os.path.dirname(sys.executable)}"])
    return m


def test_run_records_what_was_done(data, tmp_path, stand_in):
    r = runner.run("s", data / "c", tmp_path / "o", data / "ref")
    assert r["result"] == {"kind": "labels", "rows": 30, "missing": 0, "labels": {"C": 30}}
    assert json.loads((tmp_path / "o" / "run.json").read_text()) == r
    assert r["versions"] == {"stand-in": "1"} and r["settings"] == {"say": "ok"} and len(r["input_sha256"]) == 64
    with pytest.raises(runner.RunError, match="not empty"):
        runner.run("s", data / "c", tmp_path / "o", data / "ref")


@pytest.mark.parametrize("say,message", [
    ("fail", "something broke"), ("nothing", "must write one table"), ("short", "leaves out 1"), ("twice", "twice"),
    ("stranger", "not in the data"), ("type", "not reference types"), ("proportions", "do not add up")])
def test_bad_results_are_refused(data, tmp_path, stand_in, say, message):
    with pytest.raises(runner.RunError, match=message):
        runner.run("s", data / "c", tmp_path / "o", data / "ref", {"say": say})
    assert not (tmp_path / "o" / "run.json").exists()


def test_bad_requests(data, tmp_path, stand_in, capsys):
    for args, message in [((data / "s",), "is for cells"), ((data / "c", {"nope": 1}), "no setting nope")]:
        with pytest.raises(runner.RunError, match=message):
            runner.run("s", args[0], tmp_path / "o", data / "ref", *args[1:])
    with pytest.raises(ContractError, match="one folder of data"):
        check_input(tmp_path)
    with pytest.raises(ContractError, match="obs.csv"):
        check_reference(data / "c")
    assert main(["run", "zzz", "--input", "a", "--output", "b", "--reference", "c"]) == 1
    assert "no method 'zzz'" in capsys.readouterr().err


def test_marker_method(proteins, data, tmp_path, stand_in):
    d, _ = proteins
    m = json.loads((stand_in / "s.json").read_text())
    (stand_in / "s.json").write_text(json.dumps({**m, "units": ["proteins"], "needs": "markers", "positions": True}))
    (stand_in / "s.py").write_text(STAND_IN.replace("{'Z' if say == 'type' else 'C'}", "T cell"))
    args = ["run", "s", "--input", str(d / "in"), "--env", "x"]
    assert main([*args, "--output", str(tmp_path / "o"), "--markers", str(d / "markers.csv")]) == 0
    r = json.loads((tmp_path / "o" / "run.json").read_text())
    assert r["types"] == ["B cell", "Endothelium", "Epithelium", "Immune", "T cell"] and len(r["markers_sha256"]) == 64
    assert main([*args, "--output", str(tmp_path / "p"), "--reference", str(data / "ref")]) == 1      # needs --markers
    with pytest.raises(runner.RunError, match="marker table"):
        runner.run("s", d / "in", tmp_path / "p", data / "ref")
    (tmp_path / "in" / "proteins").mkdir(parents=True)
    (tmp_path / "in" / "proteins" / "intensities.csv").write_bytes((d / "in" / "proteins" / "intensities.csv").read_bytes())
    with pytest.raises(runner.RunError, match="positions.csv"):
        runner.run("s", tmp_path / "in", tmp_path / "p", d / "markers.csv")


def test_settings_file(data, tmp_path, stand_in):
    (tmp_path / "s.json").write_text('{"say": "fail"}')
    args = ["run", "s", "--input", str(data / "c"), "--reference", str(data / "ref"), "--settings", str(tmp_path / "s.json")]
    assert main([*args, "--output", str(tmp_path / "a")]) == 1
    assert main([*args, "--output", str(tmp_path / "b"), "--set", "say=ok"]) == 0


@pytest.mark.parametrize("change,message", [
    (lambda r: r[1].__setitem__(0, "T cell"), "own name"), (lambda r: r[4].__setitem__(1, "Blood"), "top-level"),
    (lambda r: r[3].__setitem__(1, "T cell"), "top-level"), (lambda r: r[1].__setitem__(2, 0), "at least one"),
    (lambda r: r[1].__setitem__(2, 0.5), "1, 0 or blank"), (lambda r: r[0].__setitem__(2, "CD99"), "CD99"),
    (lambda r: r[1].__setitem__(0, "unassigned"), "own name")])
def test_marker_tables_are_checked(tmp_path, change, message):
    rows = [list(r) for r in MARKERS]
    check_markers(table(tmp_path / "m.csv", rows), PROTEINS)
    change(rows)
    with pytest.raises(ContractError, match=message):
        check_markers(table(tmp_path / "m.csv", rows), PROTEINS)


LABELLED = [["cell", "type", "sample", "a", "b"], ["1", "T", "s1", 1, 2], ["2", "unassigned", "s1", 2, 1], ["3", "B", "s2", 0, 1]]


@pytest.mark.parametrize("change,message", [
    (lambda r: r[0].__setitem__(2, "donor"), "cell, type and sample"), (lambda r: r[0].__setitem__(4, "a"), "twice"),
    (lambda r: r[0].__setitem__(4, "c"), "not in the data: c"), (lambda r: r[1].__setitem__(1, " "), "needs a type"),
    (lambda r: r[2].__setitem__(3, "nan"), "needs a type"), (lambda r: r.__delitem__(slice(2, 4)), "two types")])
def test_labelled_cells_are_checked(tmp_path, change, message):
    rows = [list(r) for r in LABELLED]
    assert check_labelled(table(tmp_path / "l.csv", rows), ["b", "a", "z"]) == {"types": ["B", "T"], "markers": ["a", "b"]}
    change(rows)
    with pytest.raises(ContractError, match=message):
        check_labelled(table(tmp_path / "l.csv", rows), ["b", "a", "z"])


def test_method_that_learns(proteins, tmp_path, stand_in):
    d, _ = proteins
    m = json.loads((stand_in / "s.json").read_text())
    (stand_in / "s.json").write_text(json.dumps({**m, "units": ["proteins"], "needs": "labelled"}))
    (stand_in / "s.py").write_text(STAND_IN.replace("{'Z' if say == 'type' else 'C'}", "B"))
    known = table(tmp_path / "l.csv", [["cell", "type", "sample", "CD3"], *([r[0], r[1], r[2], r[3]] for r in LABELLED[1:])])
    args = ["run", "s", "--input", str(d / "in"), "--env", "x"]
    assert main([*args, "--output", str(tmp_path / "o"), "--labelled", str(known)]) == 0
    r = json.loads((tmp_path / "o" / "run.json").read_text())
    assert r["types"] == ["B", "T"] and len(r["labelled_sha256"]) == 64
    assert main([*args, "--output", str(tmp_path / "p"), "--markers", str(d / "markers.csv")]) == 1     # needs --labelled


@pytest.mark.parametrize("text,message", [("cell,a\nx,1\nx,2\n", "repeated"), ("cell,a\nx,\n", "missing value"),
                                          ("cell,a\nx,nan\n", "missing value"), ("cell,a,a\nx,1,2\n", "twice")])
def test_intensities_are_checked(tmp_path, text, message):
    (tmp_path / "proteins").mkdir()
    (tmp_path / "proteins" / "intensities.csv").write_text(text)
    with pytest.raises(ContractError, match=message):
        check_input(tmp_path)


def test_methods_are_complete():
    for name, m in runner.methods().items():
        assert {"title", "language", "licence", "script", "units", "settings"} <= set(m)
        assert (runner.METHODS / m["script"]).exists()
        assert m.get("needs", "reference") in ("reference", "markers", "labelled")
        assert f"name: celltype-{name}\n" in (runner.METHODS / f"{name}.yml").read_text()


@pytest.mark.real
@pytest.mark.parametrize("name,unit", [(n, u) for n, m in runner.methods().items() for u in m["units"] if u != "proteins"])
def test_real_method(data, tmp_path, name, unit):
    env = os.environ.get(f"CELLTYPE_RUNNER_{name.upper()}_ENV")
    if not env:
        pytest.skip(f"set CELLTYPE_RUNNER_{name.upper()}_ENV to run {name}")
    out = tmp_path / "o"
    r = runner.run(name, data / unit[0], out, data / "ref", env=env)
    rows = list(csv.DictReader(open(out / f"{r['result']['kind']}.csv", newline="")))
    if unit == "cells":
        right = sum(x["label"] == TYPES[int(x["cell"][1:]) % 3] for x in rows)
        assert right >= 27
    else:
        assert len(rows) == 30
        for x in rows:
            i = int(x["barcode"][1:])
            assert float(x[TYPES[(i + 2) % 3]]) < 0.15 and 0.3 < float(x[TYPES[i % 3]]) < 0.7


@pytest.mark.real
@pytest.mark.parametrize("name", [n for n, m in runner.methods().items() if m.get("needs") == "markers"])
def test_real_marker_method(proteins, tmp_path, name):
    env = os.environ.get(f"CELLTYPE_RUNNER_{name.upper()}_ENV")
    if not env:
        pytest.skip(f"set CELLTYPE_RUNNER_{name.upper()}_ENV to run {name}")
    d, truth = proteins
    labels = []
    for out in (tmp_path / "a", tmp_path / "b"):
        runner.run(name, d / "in", out, d / "markers.csv", {"dimensions": 5} if name == "tacit" else {}, env)
        labels.append([x["label"] for x in csv.DictReader(open(out / "labels.csv", newline=""))])
    assert labels[0] == labels[1]                                  # the same result every time
    assert sum(a == b for a, b in zip(labels[0], truth)) >= 540


@pytest.mark.real
def test_real_trees(proteins, tmp_path):
    env = os.environ.get("CELLTYPE_RUNNER_TREES_ENV")
    if not env:
        pytest.skip("set CELLTYPE_RUNNER_TREES_ENV to run trees")
    d, truth = proteins
    # two labelled samples in other units: scaling within a sample makes them comparable
    x = list(csv.reader(open(d / "in" / "proteins" / "intensities.csv", newline="")))[1:]
    known = [["cell", "type", "sample", *PROTEINS]]
    for name, unit in (("s1", 300), ("s2", 0.01)):
        known += [[f"{name}-{r[0]}", "unassigned" if t == "B cell" else t, name, *[float(v) * unit for v in r[1:]]]
                  for r, t in zip(x, truth)]
    guide, labels = table(tmp_path / "l.csv", known), []
    for out in (tmp_path / "a", tmp_path / "b"):
        runner.run("trees", d / "in", out, guide, {"check": True}, env)
        labels.append([r["label"] for r in csv.DictReader(open(out / "labels.csv", newline=""))])
    assert labels[0] == labels[1]                                  # the same result every time
    want = ["unassigned" if t == "B cell" else t for t in truth]
    assert sum(a == b for a, b in zip(labels[0], want)) >= 590
    held = list(csv.DictReader(open(tmp_path / "a" / "held_out.csv", newline="")))
    assert sum(int(r["cells"]) for r in held) == 1200 and {r["sample"] for r in held} == {"s1", "s2"}
    assert sum(int(r["cells"]) for r in held if r["type"] == r["label"]) >= 1180
    r = runner.run("trees", d / "in", tmp_path / "c", guide, {"min_score": 1.01}, env)
    assert r["result"]["labels"] == {"unassigned": 600}


def test_compare_with_known_types(tmp_path, capsys):
    from celltype_runner.cli import main
    (tmp_path / "labels.csv").write_text("cell,label\n1,PT\n2,PT\n3,DCT\n4,unassigned\n5,PT\n9,PT\n")
    known = tmp_path / "known.csv"
    known.write_text("cell,type,sample\n1,Proximal,a\n2,CD,a\n3,CD,b\n4,Proximal,b\n5,unassigned,b\n6,CD,b\n")
    names = tmp_path / "names.csv"
    args = ["compare", str(tmp_path / "labels.csv"), str(known), "--names", str(names), "--output", str(tmp_path / "o")]
    names.write_text("name,type\nPT,PT\nProximal,PT\nDCT,Distal\n")
    assert main(args) == 1 and "does not have: CD" in capsys.readouterr().err
    names.write_text("name,type\nPT,PT\nProximal,PT\nDCT,Distal\nCD,Distal\n")
    assert main(args) == 0
    assert "4 cells compared; 1 have no known type; 1 known cells have no label" in capsys.readouterr().out
    got = (tmp_path / "o" / "types.csv").read_text().split()
    assert "all,PT,2,2,1,0.5,0.5" in got and "all,Distal,2,1,1,0.5,1.0" in got
    assert "a,Distal,1,0,0,0.0," in got and "b,Distal,1,1,1,1.0,1.0" in got
    assert "b,Proximal" not in (tmp_path / "o" / "confusion.csv").read_text()
    names.write_text("name,type\nPT,PT\nPT,Distal\n")
    assert main(args) == 1 and "two types" in capsys.readouterr().err
