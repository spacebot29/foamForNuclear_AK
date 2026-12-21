#!/usr/bin/env python3
"""Compare the stress in every cell with the exact uniform solution
(generalised plane strain, sigma_zz = 0) and plot it along x."""
import re
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

p = 1e6         # Pressure on the left edge (Pa)
nu = 0.3        # Poisson ratio
tolerance = 1e-4


def read_internal_field(path):
    txt = Path(path).read_text()
    m = re.search(r"internalField\s+nonuniform\s+List<\w+>\s*(\d+)\s*\(", txt)
    if m is None:
        sys.exit("Cannot read the internal field of %s" % path)
    n = int(m.group(1))
    rows = re.findall(r"\(([^()]*)\)", txt[m.end():])[:n]
    return np.array([[float(v) for v in r.split()] for r in rows])


# Outer iterations: reaching maxOuterIter means the run did not converge
maxIter = int(re.search(r"maxOuterIter\s+(\d+);",
                        Path("system/fvSolution").read_text()).group(1))
nIter = Path("log.offbeat").read_text().count("relResidualD is")
print("Outer iterations: %d (maxOuterIter %d)" % (nIter, maxIter))
if nIter >= maxIter:
    print("Not converged")
    print("Test failed")
    sys.exit(1)

# Last time folder
times = [d for d in Path(".").iterdir()
         if d.is_dir() and re.fullmatch(r"[0-9.eE+-]+", d.name) and d.name != "0"]
if not times:
    print("No result time folder")
    print("Test failed")
    sys.exit(1)
t = max(times, key=lambda d: float(d.name))

sigma = read_internal_field(t / "sigma")    # xx xy xz yy yz zz
x = read_internal_field(t / "C")[:, 0]

# Exact solution: uniaxial pressure, zero strain in y (fixed right edge),
# free axial strain (sigma_zz = 0); top and bottom carry its traction
exact = {"xx": (0, -p), "yy": (3, -nu*p), "zz": (5, 0.0), "xy": (1, 0.0)}

passed = True
for name, (i, value) in exact.items():
    err = np.max(np.abs(sigma[:, i] - value))/p
    print("sigma_%s: exact %g MPa, maximum relative error %.3g %%"
          % (name, value/1e6, 100*err))
    passed = passed and err < tolerance

fig, ax = plt.subplots(figsize=(6, 4))
for name, (i, value) in exact.items():
    line, = ax.plot(100*x, sigma[:, i]/1e6, ".", ms=3, label=r"$\sigma_{%s}$" % name)
    ax.axhline(value/1e6, color=line.get_color(), lw=0.8)
ax.set_xlabel("x (cm)")
ax.set_ylabel("Stress (MPa)")
ax.set_ylim(-1.2, 0.2)
ax.legend(title="all cells (dots), exact (lines)", fontsize=8,
          title_fontsize=8, loc="center", ncol=4)
fig.tight_layout()
fig.savefig("sigma.png", dpi=120)

if passed:
    print("Test passed")
else:
    print("Test failed")
    sys.exit(1)
