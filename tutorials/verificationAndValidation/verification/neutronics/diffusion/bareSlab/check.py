"""
Checks of the bare-slab case (run by Allrun): see ../eigenCheck.py.

Usage: python3 check.py <cells> ... (the meshes of run/n<cells>, coarse to
fine, each twice as fine as the one before)

The tolerances were set before the runs from the errors of the discrete
eigenvalue problem of the finite-volume scheme on these meshes:
keff +3.2e-6 at 160 cells; the flux at the cell centres is sin(pi z/L)
exactly for this scheme (the half-cell distance to the boundary face acts
as an antisymmetric ghost cell), so its shape error is round-off and has
no order.
"""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import eigenCheck  # noqa: E402

meshes = [int(n) for n in sys.argv[1:]] or [10, 20, 40, 80, 160]

sys.exit(eigenCheck.check('slab', meshes, keffTol=5e-6, shapeTol=1e-9, shapeOrder=False))
