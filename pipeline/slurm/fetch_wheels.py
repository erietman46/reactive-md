#!/usr/bin/env python3
"""Install pure-Python packages (and their dependencies) into a directory
without pip, for a Python that has none (the venv-based python module of
DelftBlue's 2026 stack). The newest pure-Python wheel of each package is
downloaded from PyPI, checked against its published SHA-256 and unpacked
into TARGET; put TARGET on PYTHONPATH (pipeline/slurm/env.sh does, for
$PATCHY_RUNS/pylib).

    python3 pipeline/slurm/fetch_wheels.py TARGET pytest

Only for pure-Python packages (pytest and its dependencies); a package
without a py3-none-any wheel is an error. Needs internet (a login node).
"""
import hashlib
import io
import json
import os
import platform
import re
import sys
import urllib.request
import zipfile

CLAUSE = re.compile(r"""(\w+)\s*(<=|>=|==|!=|<|>)\s*["']([^"']*)["']""")


def _version(s):
    return tuple(int(x) for x in re.findall(r"\d+", s)[:3])


def marker_holds(marker):
    """Evaluate a PEP 508 environment marker of the simple kinds that
    pure-Python requirements use; any `extra` makes the requirement optional
    (False)."""
    if "extra" in marker:
        return False
    env = {"python_version": f"{sys.version_info[0]}.{sys.version_info[1]}",
           "python_full_version": platform.python_version(),
           "sys_platform": sys.platform, "platform_system": platform.system(),
           "os_name": os.name, "implementation_name": sys.implementation.name,
           "platform_python_implementation": platform.python_implementation()}

    def one(m):
        key, op, val = m.groups()
        have = env.get(key, "")
        a, b = (_version(have), _version(val)) if key.startswith("python") else (have, val)
        return str({"<": a < b, "<=": a <= b, ">": a > b, ">=": a >= b, "==": a == b, "!=": a != b}[op])

    expr = CLAUSE.sub(one, marker)
    if not re.fullmatch(r"[\s()]*(?:(?:True|False|and|or|not)[\s()]*)*", expr):
        raise SystemExit(f"fetch_wheels: cannot evaluate the marker {marker!r}")
    return eval(expr)  # only True/False/and/or/not/parentheses remain


def requirement_name(req):
    """`pluggy<2,>=1.5; python_version < "3.11"` -> (`pluggy`, marker or '')."""
    spec, _, marker = req.partition(";")
    name = re.match(r"\s*([A-Za-z0-9][A-Za-z0-9._-]*)", spec).group(1)
    return re.sub(r"[-_.]+", "-", name).lower(), marker.strip()


def install(name, target, done):
    if name in done:
        return
    done.add(name)
    with urllib.request.urlopen(f"https://pypi.org/pypi/{name}/json", timeout=60) as r:
        meta = json.load(r)
    wheels = [u for u in meta["urls"] if u["packagetype"] == "bdist_wheel" and u["filename"].endswith("-none-any.whl")]
    if not wheels:
        raise SystemExit(f"fetch_wheels: {name} {meta['info']['version']} has no pure-Python wheel")
    w = wheels[0]
    with urllib.request.urlopen(w["url"], timeout=120) as r:
        data = r.read()
    if hashlib.sha256(data).hexdigest() != w["digests"]["sha256"]:
        raise SystemExit(f"fetch_wheels: checksum mismatch for {w['filename']}")
    zipfile.ZipFile(io.BytesIO(data)).extractall(target)
    print(f"fetch_wheels: {w['filename']} -> {target}")
    for req in meta["info"].get("requires_dist") or []:
        dep, marker = requirement_name(req)
        if not marker or marker_holds(marker):
            install(dep, target, done)


def main():
    if len(sys.argv) < 3:
        raise SystemExit(__doc__)
    target = os.path.abspath(sys.argv[1])
    os.makedirs(target, exist_ok=True)
    done = set()
    for name in sys.argv[2:]:
        install(re.sub(r"[-_.]+", "-", name).lower(), target, done)


if __name__ == "__main__":
    main()
