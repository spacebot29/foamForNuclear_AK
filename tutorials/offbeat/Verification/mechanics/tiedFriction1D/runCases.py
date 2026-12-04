#!/usr/bin/env python3
"""
Writes and runs the cases of a tied-friction verification folder.

Run from the case folder (it must contain case.py) with the OpenFOAM and
OFFBEAT environment sourced:  python3 ../runCases.py [slices ...]
One run folder is created per variant and slice count, e.g. N10_mu10.
"""

import importlib
import os
import shutil
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.getcwd())

from makeCase import writeCase


def runName(N, variant):
    return "N%d_%s" % (N, variant)


def runAll(case, slices=None):
    for exe in ("blockMesh", "offbeat"):
        if shutil.which(exe) is None:
            sys.exit("%s not found: source the OpenFOAM/OFFBEAT environment" % exe)

    for variant, options in case.VARIANTS.items():
        for N in (slices or case.SLICES):
            path = runName(N, variant)
            print("Running %s/%s ..." % (case.NAME, path), flush=True)

            writeCase(path, case.rod(N, **options), case.temperatures(N))

            for cmd in ("blockMesh", "offbeat"):
                with open(path + "/log." + cmd, "w") as log:
                    rc = subprocess.call([cmd], cwd=path, stdout=log,
                                         stderr=subprocess.STDOUT)
                if rc != 0:
                    sys.exit("%s failed in %s (see log.%s)" % (cmd, path, cmd))


if __name__ == "__main__":
    case = importlib.import_module("case")
    runAll(case, [int(a) for a in sys.argv[1:]] or None)
