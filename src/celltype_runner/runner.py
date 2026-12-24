"""Find a method, run it in its environment, and check what it wrote."""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import time
from pathlib import Path

from . import __version__
from .contract import ContractError, check_input, check_labelled, check_markers, check_output, check_reference, digest, write_json

METHODS = Path(__file__).parent / "methods"
CONFIG = Path(os.environ.get("CELLTYPE_RUNNER_CONFIG") or Path.home() / ".config" / "celltype-runner.json")


class RunError(RuntimeError):
    """The method could not be run, or failed."""


def methods() -> dict[str, dict]:
    return {p.stem: json.loads(p.read_text(encoding="utf-8")) for p in sorted(METHODS.glob("*.json"))}


def get(name: str) -> dict:
    m = methods().get(name)
    if m is None:
        raise RunError(f"no method {name!r}; there are: {', '.join(methods())}")
    return m


def conda() -> str | None:
    return next((c for c in ("micromamba", "mamba", "conda") if shutil.which(c)), None)


def environment(name: str, given: str | None = None) -> list[str]:
    """What goes before the method's own command. In order: `given`, the config file, then a
    conda environment called celltype-<method>.

    A folder is an environment itself (conda or venv); anything else is a conda environment's name.
    """
    if not given and CONFIG.exists():
        given = json.loads(CONFIG.read_text(encoding="utf-8")).get("environments", {}).get(name)
    given = given or f"celltype-{name}"
    if os.sep in given:
        bin_ = Path(given).expanduser() / "bin"
        if not bin_.is_dir():
            raise RunError(f"{given} is not an environment (it has no bin folder)")
        return ["env", f"PATH={bin_}{os.pathsep}{os.environ.get('PATH', '')}"]
    tool = conda()
    if tool is None:
        raise RunError(f"conda, mamba or micromamba is needed to find the environment {given!r}; or pass --env with its folder")
    return [tool, "run", "-n", given]


def command(name: str, env: str | None) -> list[str]:
    m = get(name)
    script = METHODS / m["script"]
    return [*environment(name, env), "Rscript" if script.suffix == ".R" else "python", str(script)]


def probe(name: str, env: str | None = None) -> dict:
    """The versions in a method's environment. Fails if the method is not installed there."""
    p = subprocess.run([*command(name, env), "--versions"], capture_output=True, text=True)
    if p.returncode:
        raise RunError(f"{name} is not installed there: {p.stderr.strip()[-600:]}")
    return json.loads(p.stdout.strip().splitlines()[-1])


def run(name: str, inp: Path, out: Path, guide: Path, settings: dict | None = None, env: str | None = None,
        timeout: float | None = None) -> dict:
    """Run a method. `guide` is what the method needs: a reference folder, a marker table or a
    table of labelled cells. `out` must be new or empty. Returns what is also written to run.json."""
    m = get(name)
    inp, out, guide = Path(inp).resolve(), Path(out).resolve(), Path(guide).resolve()
    info = check_input(inp)
    if info["unit"] not in m["units"]:
        raise RunError(f"{name} is for {' and '.join(m['units'])}, and the data are {info['unit']}")
    needs = m.get("needs", "reference")
    if needs == "markers":
        if not guide.is_file():
            raise RunError(f"{name} needs a marker table (a .csv file)")
        types = check_markers(guide, info["genes"])["types"]
    elif needs == "labelled":
        if not guide.is_file():
            raise RunError(f"{name} needs a table of labelled cells (a .csv file)")
        types = check_labelled(guide, info["genes"])["types"]
    else:
        types = check_reference(guide)["types"]
    if m.get("positions") and not info.get("positions"):
        raise RunError(f"{name} uses the cells' positions: add {info['unit']}/positions.csv")
    job = json.loads((inp / "job.json").read_text(encoding="utf-8")) if (inp / "job.json").exists() else {}
    chosen = {**(job.get("settings") or {}), **(settings or {})}
    unknown = set(chosen) - set(m["settings"])
    if unknown:
        raise RunError(f"{name} has no setting {', '.join(sorted(unknown))}; it has: {', '.join(m['settings'])}")
    chosen = {**{k: v["default"] for k, v in m["settings"].items()}, **chosen}
    if out.exists() and any(out.iterdir()):
        raise RunError(f"{out} is not empty")
    out.mkdir(parents=True, exist_ok=True)
    versions = probe(name, env)
    write_json(out / "settings.json", chosen)
    record = {"method": name, "runner": __version__, "versions": versions, "settings": chosen, "unit": info["unit"],
              "input_sha256": digest(inp), f"{needs}_sha256": digest(guide), "types": types}
    start = time.time()
    with open(out / "log.txt", "w", encoding="utf-8") as log:
        try:
            p = subprocess.run([*command(name, env), str(inp), str(out), str(guide)], stdout=log, stderr=subprocess.STDOUT,
                               timeout=timeout)
        except subprocess.TimeoutExpired:
            raise RunError(f"{name} was stopped after {timeout:g} s") from None
    record["seconds"] = round(time.time() - start, 1)
    if p.returncode:
        tail = (out / "log.txt").read_text(encoding="utf-8", errors="replace").strip()[-800:]
        raise RunError(f"{name} failed (status {p.returncode}); the end of log.txt:\n{tail}")
    try:
        record["result"] = check_output(out, info, types)
    except ContractError as e:
        raise RunError(f"{name} gave an unusable result: {e}") from None
    (out / "settings.json").unlink()
    write_json(out / "run.json", record)
    return record
