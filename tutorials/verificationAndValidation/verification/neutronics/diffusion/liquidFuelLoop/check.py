"""
Checks of the liquid-fuel loop case (run by Allrun).

Usage: python3 check.py <cells> ... (the forward runs run/n<cells>, core
cells coarse to fine, each twice as fine as the one before; the adjoint run
run/adjoint<finest>)

One group, one precursor group (lambda, beta), plug flow u around a loop of
a core of length Lc and an out-of-core part of length Ll (transit times
tc = Lc/u, tl = Ll/u), no precursor diffusion. With a flat flux phi0 in the
core and no neutron exchange with the loop, the precursors born in the core
decay there with the fraction
    f = 1 - (1 - e^(-lambda tc)) (1 - e^(-lambda tl))
            / (lambda tc (1 - e^(-lambda (tc + tl)))),
and the core balance Sr phi0 = ((1 - beta) + beta f) nuSf phi0/k gives
    k = k_inf (1 - beta (1 - f)),  k_inf = nuSf/Sr.
The case approaches this limit with a large D in the core (100 m: the flux
is flat to 1e-5 and keff within about 1e-9 of the limit; larger values make
the flux solves lose digits) and a negligible one in the loop (harmonic face
value at the core-loop faces about 2 D_loop/h).

Discrete reference, computed here: the same finite-volume equations on the
cells of the run (diffusion with harmonic face values of D, cyclic; steady
precursors with upwind convection, cyclic), keff by power iteration, the
precursors of each iteration from its fission source as in the solver.
Tolerances set before the runs with this model: keff error +4.29e-6 at 160
core cells, order 0.998, keff extrapolated with order 1 8.6e-9 from the
flat-flux value; the adjoint keff equal to the forward one (discrete
adjoint: transposed upwind convection, symmetric diffusion).
"""

import math
import os
import re
import sys

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '../../../../common'))
import verification as v  # noqa: E402

meshes = [int(n) for n in sys.argv[1:]] or [10, 20, 40, 80, 160]
first = f'run/n{meshes[0]}'
nuclearData = f'{first}/constant/neutroRegion/nuclearData'


def xs(key, zone):
    return v.read_group_list(nuclearData, key, zone)[0]


lam, beta = xs('lambda', 'core'), xs('Beta', 'core')
Src, nsf, Dc = xs('sigmaRemoval', 'core'), xs('nuSigmaEff', 'core'), xs('D', 'core')
Srl, Dl = xs('sigmaRemoval', 'loop'), xs('D', 'loop')
text = open(f'{first}/system/neutroRegion/blockMeshDict').read()
vertices = re.findall(r'\(\s*(\S+)\s+(\S+)\s+(\S+)\s*\)',
                      text[text.index('vertices'):text.index('blocks')])
Lc, L = float(vertices[4][2]), float(vertices[8][2])
Ll = L - Lc
u = float(re.search(r'internalField\s+uniform\s+\(\s*\S+\s+\S+\s+(\S+)\s*\)',
                    open(f'{first}/0/neutroRegion/U').read()).group(1))

tc, tl = Lc/u, Ll/u
f = 1 - ((1 - math.exp(-lam*tc))*(1 - math.exp(-lam*tl))
         / (lam*tc*(1 - math.exp(-lam*(tc + tl)))))
kRef = nsf/Src*(1 - beta*(1 - f))


def cyclic_tridiagonal(a, b, c, d):
    """Solve a_i x_(i-1) + b_i x_i + c_i x_(i+1) = d_i, indices cyclic."""
    n = len(d)
    gamma = -b[0]
    bb = b[:]
    bb[0] -= gamma
    bb[-1] -= c[-1]*a[0]/gamma

    def thomas(rhs):
        cp, dp = [0.0]*n, [0.0]*n
        cp[0], dp[0] = c[0]/bb[0], rhs[0]/bb[0]
        for i in range(1, n):
            m = bb[i] - a[i]*cp[i-1]
            cp[i] = c[i]/m if i < n - 1 else 0.0
            dp[i] = (rhs[i] - a[i]*dp[i-1])/m
        x = [0.0]*n
        x[-1] = dp[-1]
        for i in range(n - 2, -1, -1):
            x[i] = dp[i] - cp[i]*x[i+1]
        return x

    y = thomas(d)
    w = [0.0]*n
    w[0], w[-1] = gamma, c[-1]
    q = thomas(w)
    factor = ((y[0] + a[0]/gamma*y[-1])/(1 + q[0] + a[0]/gamma*q[-1]))
    return [yi - factor*qi for yi, qi in zip(y, q)]


def keff_discrete(nc):
    nl = round(nc*Ll/Lc)
    n, h = nc + nl, Lc/nc
    core = [i < nc for i in range(n)]
    D = [Dc if c else Dl for c in core]
    Sr = [Src if c else Srl for c in core]
    F = [nsf if c else 0.0 for c in core]
    Df = [2*D[i]*D[(i + 1) % n]/(D[i] + D[(i + 1) % n]) for i in range(n)]
    a = [-Df[i-1]/h**2 for i in range(n)]
    c = [-Df[i]/h**2 for i in range(n)]
    b = [Sr[i] + (Df[i-1] + Df[i])/h**2 for i in range(n)]
    g, r = u/h/(u/h + lam), u/h + lam
    phi, k = [1.0 if cc else 0.0 for cc in core], 1.0
    for it in range(1000):
        S = [F[i]*phi[i] for i in range(n)]
        s = 0.0
        for i in range(n):
            s = g*s + beta*S[i]/(k*r)
        C, prev = [], s/(1 - g**n)
        for i in range(n):
            prev = g*prev + beta*S[i]/(k*r)
            C.append(prev)
        new = cyclic_tridiagonal(a, b, c, [(1 - beta)*S[i]/k + lam*C[i]
                                           for i in range(n)])
        production = sum(F[i]*new[i] for i in range(n))
        knew = k*production/sum(S)
        phi = [x*sum(S)/production for x in new]
        if abs(knew - k) < 1e-15*k:
            return knew
        k = knew
    raise RuntimeError('keff_discrete: not converged')


print(f'flat-flux keff {kRef:.12f} (f {f:.10f}, k_inf {nsf/Src}, Lc {Lc} m, '
      f'Ll {Ll} m, u {u} m/s)\n')
print(f'{"cells":>6} {"keff":>18} {"discrete":>18} {"difference":>11} '
      f'{"error":>11} {"order":>7}')
checks = v.Checks('Liquid-fuel loop, diffusion eigenvalue with precursor '
                  'drift')
keffs, errors = [], []
for i, n in enumerate(meshes):
    history = v.keff_history(f'run/n{n}/log.GeN-Foam')
    keff = history[-1]
    kDisc = keff_discrete(n)
    keffs.append(keff)
    errors.append((keff - kRef)/kRef)
    order = v.observed_order(errors[i-1], errors[i]) if i else math.nan
    print(f'{n:>6} {keff:>18.15f} {kDisc:>18.15f} {(keff - kDisc)/kDisc:>11.2e} '
          f'{errors[i]:>11.3e} {order:>7.4f}')
    checks.add(f'keff = discrete, {n} core cells', keff, kDisc, 1e-10,
               relative=True)
checks.add('observed order of the keff error',
           v.observed_order(errors[-2], errors[-1]), 1.0, 0.1)
checks.add('keff extrapolated with order 1',
           v.richardson(keffs[-2], keffs[-1], 1), kRef, 5e-8, relative=True)
checks.add('keff change at the last iteration, finest mesh',
           abs(history[-1] - history[-2]), 0.0, 1e-10*keffs[-1])
kAdj = v.keff_history(f'run/adjoint{meshes[-1]}/log.GeN-Foam')[-1]
print(f'\nadjoint keff {kAdj:.15f} on {meshes[-1]} core cells')
checks.add('adjoint keff = forward keff, finest mesh', kAdj, keffs[-1], 1e-10,
           relative=True)
sys.exit(checks.report())
