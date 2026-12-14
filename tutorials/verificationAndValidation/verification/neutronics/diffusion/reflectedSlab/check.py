"""
Checks of the reflected-slab case (run by Allrun): see ../eigenCheck.py.

Usage: python3 check.py <cells> ... (the core cell counts of
run/<scheme>/n<cells>, coarse to fine, each twice the one before)

The tolerances were set before the runs from the errors of the discrete
eigenvalue problem of the finite-volume scheme on these meshes, at 192 core
cells:
- linear interpolation of D (arithmetic mean at the core-reflector face, an
  interface resistance in error by O(h)): keff -5.6e-5, flux shape 2.4e-4,
  observed orders 0.88 and 0.92 (first order, not yet asymptotic), keff
  extrapolated with order 1 -9.2e-6;
- harmonic interpolation (flux-continuous for a piecewise-constant D):
  keff +4.6e-6, flux shape 1.4e-5, orders 2.00, keff extrapolated with
  order 2 +1.0e-9.
"""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import eigenCheck  # noqa: E402

meshes = [int(n) for n in sys.argv[1:]] or [12, 24, 48, 96, 192]

failed = eigenCheck.check(
    'reflectedSlab', meshes, keffTol=1e-4, shapeTol=5e-4, order=1,
    extrapolatedTol=2e-5, runDir='run/linear',
    title='Reflected slab, linear interpolation of D')
failed += eigenCheck.check(
    'reflectedSlab', meshes, keffTol=1e-5, shapeTol=3e-5,
    runDir='run/harmonic',
    title='Reflected slab, harmonic interpolation of D')

sys.exit(failed)
