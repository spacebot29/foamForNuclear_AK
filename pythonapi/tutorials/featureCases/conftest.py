"""
Shared helpers of the tests of the feature-case tutorials (test_featureCases_MHD.py).

The tests run the tutorial scripts in a copy of the tutorial folder (in pytest's tmp_path) and in a
separate Python process: the tutorials share module names (case.py, mesh.py), and the run must not
write into the source tree. They need the OpenFOAM and foamForNuclear executables (blockMesh,
foamDictionary, GeN-Foam) in the environment.
"""
import os
import shutil
import subprocess
import sys

import numpy as np
import pytest

FEATURE_DIR = os.path.dirname(os.path.abspath(__file__))

# The committed tutorials that the Python tutorials reproduce
REFERENCE_DIR = os.path.normpath(
    os.path.join(FEATURE_DIR, "..", "..", "..", "tutorials", "featureCases"))


def pytest_configure(config):
    config.addinivalue_line(
        "markers",
        "slow: runs a simulation (minutes). Deselect with -m 'not slow'.",
    )


def copy_tutorial(name: str, dest) -> str:
    """Copy the Python tutorial `name` (scripts only) into `dest`; return its path."""
    target = os.path.join(str(dest), name)
    shutil.copytree(
        os.path.join(FEATURE_DIR, name), target,
        ignore=shutil.ignore_patterns("case", "figures", "__pycache__"))
    return target


def run_python(cwd: str, code: str, timeout: float = 1800) -> None:
    """Run Python `code` in a new interpreter in `cwd`; fail the test on error."""
    p = subprocess.run(
        [sys.executable, "-c", code], cwd=cwd, timeout=timeout,
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if p.returncode != 0:
        pytest.fail(f"Python in {cwd} exited with {p.returncode}:\n{p.stdout[-3000:]}")


def run_command(cwd: str, args: list[str], log: str) -> None:
    """Run an executable in `cwd`, output to `log`; fail the test on error."""
    with open(os.path.join(cwd, log), "w") as f:
        p = subprocess.run(args, cwd=cwd, stdout=f, stderr=subprocess.STDOUT)
    if p.returncode != 0:
        pytest.fail(f"{' '.join(args)} in {cwd} exited with {p.returncode}, see {log}")


def reference_case(name: str, dest, mesh_dicts: dict[str, str] | None = None) -> str:
    """
    A meshed copy of the committed tutorial `name` (blockMesh of every region with a
    blockMeshDict, as its Allrun), or skip if the tutorial is not there. `mesh_dicts` gives,
    for a region meshed from another region's dictionary, that dictionary (as the Allrun's
    `blockMesh -region <region> -dict <path>`).
    """
    src = os.path.join(REFERENCE_DIR, name)
    if not os.path.isdir(src):
        pytest.skip(f"committed tutorial not found: {src}")
    target = os.path.join(str(dest), "reference", name)
    shutil.copytree(src, target)
    for region in sorted(os.listdir(os.path.join(target, "system"))):
        if os.path.isfile(os.path.join(target, "system", region, "blockMeshDict")):
            run_command(target, ["blockMesh", "-region", region], f"log.blockMesh.{region}")
    for region, path in (mesh_dicts or {}).items():
        run_command(target, ["blockMesh", "-region", region, "-dict", path], f"log.blockMesh.{region}")
    return target


def last_pressure_gradient(caseFolder: str) -> float:
    """The last 'pressure gradient = G' [Pa/m] that meanVelocityForce prints in log.GeN-Foam."""
    G = None
    with open(os.path.join(caseFolder, "log.GeN-Foam")) as f:
        for line in f:
            if "pressure gradient =" in line:
                G = float(line.split("pressure gradient =")[1].split()[0])
    if G is None:
        pytest.fail(f"no 'pressure gradient =' line in {caseFolder}/log.GeN-Foam")
    return G


# ---------------------------------------------------------------------------
# Dictionary-level comparison of two cases

def _dict_files(case: str) -> set[str]:
    out = set()
    for top in ("system", "constant", "0"):
        for d, dirs, files in os.walk(os.path.join(case, top)):
            dirs[:] = [x for x in dirs if x != "polyMesh"]
            for f in files:
                p = os.path.join(d, f)
                with open(p, "rb") as fh:
                    if b"FoamFile" in fh.read(4096):
                        out.add(os.path.relpath(p, case))
    return out


def _canonical(path: str):
    """The dictionary as OpenFOAM reads it (macros and #eval expanded), parsed by foamlib."""
    import foamlib
    r = subprocess.run(["foamDictionary", "-precision", "17", "-expand", path],
                       capture_output=True, text=True)
    if r.returncode != 0:
        pytest.fail(f"foamDictionary failed on {path}:\n{r.stderr}")
    d = foamlib.FoamFile.loads(r.stdout, include_header=True)
    header = d.get("FoamFile", {})
    d["FoamFile"] = {k: header[k] for k in ("class", "object") if k in header}
    return d


def _norm(v):
    if hasattr(v, "items") and not isinstance(v, (str, bytes)):
        return {(k[1:-1] if isinstance(k, str) and len(k) > 1 and k[0] == k[-1] == '"' else k): _norm(x)
                for k, x in v.items()}
    if isinstance(v, np.ndarray):
        return ("array", v.shape, tuple(np.asarray(v, dtype=float).ravel().tolist()))
    if isinstance(v, (list, tuple)):
        return ("list", tuple(_norm(x) for x in v))
    if isinstance(v, (bool, np.bool_)):
        return ("bool", bool(v))
    if isinstance(v, (int, float, np.integer, np.floating)):
        return ("num", float(v))
    return ("other", repr(v))


def _diff(a, b, path: str, out: set) -> None:
    if isinstance(a, dict) and isinstance(b, dict):
        for k in set(a) | set(b):
            p = f"{path}/{k}"
            if k not in b:
                out.add(("only in API", p))
            elif k not in a:
                out.add(("only in tutorial", p))
            else:
                _diff(a[k], b[k], p, out)
    elif a != b:
        out.add(("differs", path))


def compare_cases(api: str, ref: str) -> set[tuple[str, str, str]]:
    """
    Differences between the case written by the API and the committed tutorial, both meshed:
    a set of (kind, file, entry path). Entries are compared as OpenFOAM reads them, without
    regard to order, formatting, comments or the quotes of keys. blockMeshDict files are left
    out (the API names its vertices); every polyMesh file is compared byte for byte instead.
    """
    out = set()
    fa, fb = _dict_files(api), _dict_files(ref)
    out |= {("file only in API", f, "") for f in fa - fb}
    out |= {("file only in tutorial", f, "") for f in fb - fa}
    for rel in sorted(fa & fb):
        if os.path.basename(rel) == "blockMeshDict":
            continue
        d = set()
        _diff(_norm(_canonical(os.path.join(api, rel))), _norm(_canonical(os.path.join(ref, rel))), "", d)
        out |= {(kind, rel, path) for kind, path in d}
    meshes = set()
    for case in (api, ref):
        for d, dirs, files in os.walk(os.path.join(case, "constant")):
            if os.path.basename(d) == "polyMesh":
                meshes |= {os.path.join(os.path.relpath(d, case), f) for f in files}
    for rel in sorted(meshes):
        pa, pb = os.path.join(api, rel), os.path.join(ref, rel)
        if not os.path.exists(pa):
            out.add(("mesh file only in tutorial", rel, ""))
        elif not os.path.exists(pb):
            out.add(("mesh file only in API", rel, ""))
        elif open(pa, "rb").read() != open(pb, "rb").read():
            out.add(("mesh file differs", rel, ""))
    return out
