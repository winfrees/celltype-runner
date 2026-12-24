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
from celltype_runner.contract import ContractError, check_input, check_reference

TYPES = ["A/B", "C", "D"]
STAND_IN = '''
import json, sys
from pathlib import Path
if sys.argv[1:] == ["--versions"]:
    print(json.dumps({"stand-in": "1"})); sys.exit()
inp, out = Path(sys.argv[1]), Path(sys.argv[2])
say = json.loads((out / "settings.json").read_text())["say"]
names = (inp / "cells" / "barcodes.tsv").read_text().split()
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


@pytest.fixture
def stand_in(tmp_path, monkeypatch):
    m = tmp_path / "methods"
    m.mkdir()
    (m / "s.py").write_text(STAND_IN)
    (m / "s.json").write_text(json.dumps({"title": "Stand-in", "language": "Python", "licence": "none", "script": "s.py",
                                          "units": ["cells"], "settings": {"say": {"default": "ok", "help": ""}}}))
    monkeypatch.setattr(runner, "METHODS", m)
    monkeypatch.setattr(runner, "environment", lambda name, given=None: ["env", f"PATH={os.path.dirname(sys.executable)}"])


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
    with pytest.raises(ContractError, match="cells/ or spots/"):
        check_input(tmp_path)
    with pytest.raises(ContractError, match="obs.csv"):
        check_reference(data / "c")
    assert main(["run", "zzz", "--input", "a", "--output", "b", "--reference", "c"]) == 1
    assert "no method 'zzz'" in capsys.readouterr().err


def test_methods_are_complete():
    for name, m in runner.methods().items():
        assert {"title", "language", "licence", "script", "units", "settings"} <= set(m)
        assert (runner.METHODS / m["script"]).exists()
        assert f"name: celltype-{name}\n" in (runner.METHODS / f"{name}.yml").read_text()


@pytest.mark.real
@pytest.mark.parametrize("name,unit", [(n, u) for n, m in runner.methods().items() for u in m["units"]])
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
