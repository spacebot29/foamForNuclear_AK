"""
Checks of the cross-section parametrization case (run by Allrun).

Usage: python3 check.py <cells> (the mesh of run/<law>/n<cells>)

Reference: with one variable and polyharmonicSplineMode 1 (default) each
cross section is linear between the two states in g(TFuel), g = TFuel (lin),
ln TFuel (log), sqrt(TFuel) (sqrt):
    X = X_ref + (X_hot - X_ref) (g(T) - g(T_ref))/(g(T_hot) - g(T_ref)).
For a uniform temperature the cross sections are uniform, and the discrete
eigenvalue of the bare slab is keff = nuSigmaEff/(sigmaRemoval + D mu_h), with
mu_h = (4/h^2) sin^2(pi h/(2 L)) the eigenvalue of the discrete operator for
sin(pi z/L), which is its eigenvector (the half-cell distance to the
zero-flux face acts as an antisymmetric ghost cell). States, temperatures and
L are read from the runs; the tolerance is round-off.
"""

import math
import os
import re
import sys

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '../../../../common'))
import verification as v  # noqa: E402

n = int(sys.argv[1]) if len(sys.argv) > 1 else 40
laws = {'lin': lambda t: t, 'log': lambda t: math.log(max(t, 0.01)),
        'sqrt': lambda t: math.sqrt(max(t, 0.0))}


def state(path, name):
    text = v.zone_text(path, name)
    T = float(re.search(r'TFuel\s+([^\s;]+)\s*;', text).group(1))
    xs = {k: float(re.search(k + r'\s+nonuniform\s+List<scalar>\s+1\s*\(\s*'
                             r'([^\s)]+)\s*\)', text).group(1))
          for k in ('nuSigmaEff', 'sigmaRemoval', 'D')}
    return T, xs


checks = v.Checks('Parametrized cross sections, bare slab, one-group diffusion')
results = {}
for law, g in laws.items():
    case = f'run/{law}/n{n}'
    nuclearData = f'{case}/constant/neutroRegion/nuclearData'
    Tref, ref = state(nuclearData, 'reference')
    Thot, hot = state(nuclearData, 'hot')
    T = v.read_field(f'{case}/0/neutroRegion/TFuel')
    w = (g(T) - g(Tref))/(g(Thot) - g(Tref))
    xs = {k: ref[k] + (hot[k] - ref[k])*w for k in ref}
    L = v.read_scalar(f'{case}/system/neutroRegion/blockMeshDict', 'dz')
    h = L/n
    mu = 4/h**2*math.sin(math.pi*h/(2*L))**2
    kRef = xs['nuSigmaEff']/(xs['sigmaRemoval'] + xs['D']*mu)
    keff = v.read_keff(case, '1')
    results[law] = keff
    print(f'{law:>4}: weight {w:.10f}, nuSigmaEff {xs["nuSigmaEff"]:.10f}, '
          f'sigmaRemoval {xs["sigmaRemoval"]:.10f}, D {xs["D"]:.10f}; '
          f'keff {keff:.15f} (reference {kRef:.15f})')
    checks.add(f'keff, law {law}', keff, kRef, 1e-10, relative=True)

checks.add_minimum('|keff(log) - keff(lin)| (the laws give different results)',
                   abs(results['log'] - results['lin']), 1e-5)
sys.exit(checks.report())
