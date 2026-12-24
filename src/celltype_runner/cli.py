"""celltype-runner: list, install, check and run cell typing methods."""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

from .contract import ContractError
from .runner import METHODS, RunError, conda, get, methods, probe, run


def _setting(text):
    k, sep, v = text.partition("=")
    if not sep:
        raise argparse.ArgumentTypeError("give settings as name=value")
    try:
        return k, json.loads(v)
    except ValueError:
        return k, v


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="celltype-runner", description=__doc__)
    sub = ap.add_subparsers(dest="do", required=True)
    sub.add_parser("list", help="the methods, their licences and settings")
    p = sub.add_parser("install", help="create a method's conda environment (celltype-<method>)")
    p.add_argument("method")
    p = sub.add_parser("check", help="show the versions in a method's environment")
    p.add_argument("method")
    p.add_argument("--env")
    p = sub.add_parser("run", help="type cells, or estimate proportions in spots")
    p.add_argument("method")
    p.add_argument("--input", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument("--reference", type=Path, help="labelled cells, for methods that compare with a reference")
    g.add_argument("--markers", type=Path, help="a marker table, for methods that use one")
    g.add_argument("--labelled", type=Path, help="a table of cells with known types, for methods that learn from one")
    p.add_argument("--set", type=_setting, action="append", default=[], metavar="NAME=VALUE")
    p.add_argument("--settings", type=Path, help="a .json file with settings; --set goes over it")
    p.add_argument("--env", help="the environment: a conda name, or a folder")
    p.add_argument("--timeout", type=float, help="seconds")
    a = ap.parse_args(argv)
    try:
        if a.do == "list":
            for n, m in methods().items():
                print(f"{n}: {m['title']}\n  for {', '.join(m['units'])}; needs {m.get('needs', 'reference')}; {m['language']}; {m['licence']}")
                for k, s in m["settings"].items():
                    print(f"  {k}={json.dumps(s['default'])}  {s['help']}")
        elif a.do == "install":
            m = get(a.method)
            tool = conda()
            if tool is None:
                raise RunError("conda, mamba or micromamba is needed")
            cmd = [tool, *([] if tool == "micromamba" else ["env"]), "create", "-y", "-n", f"celltype-{a.method}",
                   "-f", str(METHODS / f"{a.method}.yml")]
            print(" ".join(cmd), flush=True)
            status = subprocess.call(cmd)
            if status or "r_github" not in m:
                return status
            # a package that is only on GitHub, at a fixed commit
            args = [str(METHODS / "install_github.R"), *m["r_github"].split("@"), *m.get("drop_exports", [])]
            print("Rscript", *args, flush=True)
            return subprocess.call([tool, "run", "-n", f"celltype-{a.method}", "Rscript", *args])
        elif a.do == "check":
            print(json.dumps(probe(a.method, a.env)))
        else:
            needs = get(a.method).get("needs", "reference")
            if getattr(a, needs) is None:
                raise RunError(f"{a.method} needs --{needs}")
            settings = json.loads(a.settings.read_text(encoding="utf-8")) if a.settings else {}
            r = run(a.method, a.input, a.output, getattr(a, needs), {**settings, **dict(a.set)}, a.env, a.timeout)
            print(json.dumps({k: r[k] for k in ("method", "seconds", "result")}, indent=1))
    except (RunError, ContractError, OSError, ValueError) as e:
        print(f"celltype-runner: {e}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
