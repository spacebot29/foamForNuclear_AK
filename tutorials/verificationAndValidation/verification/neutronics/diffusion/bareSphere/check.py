"""
Checks of the bare-sphere case (run by Allrun): see ../eigenCheck.py.

Usage: python3 check.py <cells> ... (the meshes of run/n<cells>, coarse to
fine, each twice as fine as the one before)

The tolerances were set before the runs from the errors of the discrete
eigenvalue problem of the finite-volume scheme on these meshes:
keff -9.0e-7 and flux shape 2.5e-5 at 160 cells, order 2.00.
"""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import eigenCheck  # noqa: E402

meshes = [int(n) for n in sys.argv[1:]] or [10, 20, 40, 80, 160]

sys.exit(eigenCheck.check('sphere', meshes, keffTol=2e-6, shapeTol=5e-5))
