#!/usr/bin/env python3
"""Checks of the tutorial 3D_heatedTubeCoupledWater (pure Python, no numpy).

At the last written time:
1. heat into the water (heatFlux.structure x volumetricArea x V) against the heat
   generated in the tube (Q x V);
2. wall temperature: area-average of the face temperatures of the coupled patch
   per water cell against the structure temperature of the cell (fixedPower);
3. htc of the water against Dittus-Boelter at the local state.
Prints one line per check: name, value, tolerance, PASS/FAIL. Exit 1 on failure.
"""
import math, os, re, sys

case = sys.argv[1] if len(sys.argv) > 1 else '.'
times = [d for d in os.listdir(case) if re.fullmatch(r'[0-9.]+', d) and float(d) > 0]
t = max(times, key=float)


def internal(path):
    s = open(path).read()
    m = re.search(r'internalField\s+nonuniform\s+List<(\w+)>\s*(\d+)\s*\(', s)
    if not m:
        return float(re.search(r'internalField\s+uniform\s+([^;]+);', s).group(1))
    n = int(m.group(2))
    body = s[m.end():]
    if m.group(1) == 'scalar':
        return [float(x) for x in body.split(')', 1)[0].split()[:n]]
    return [[float(x) for x in v.split()] for v in re.findall(r'\(([^()]+)\)', body)[:n]]


def patch(path, name, kind='scalar'):
    s = open(path).read()
    i = s.index('boundaryField')
    j = re.search(r'\n\s*' + re.escape(name) + r'\s*\n\s*\{', s[i:]).end() + i
    m = re.search(r'\bvalue\s+nonuniform\s+List<' + kind + r'>\s*(\d+)\s*\(', s[j:])
    n = int(m.group(1))
    body = s[j + m.end():]
    if kind == 'scalar':
        return [float(x) for x in body.split(')', 1)[0].split()[:n]]
    return [[float(x) for x in v.split()] for v in re.findall(r'\(([^()]+)\)', body)[:n]]


def poly(c, T):
    return sum(ci*T**i for i, ci in enumerate(c))


def coeffs(path, name):
    s = open(path).read()
    return [float(x) for x in re.search(name + r'<8>\s*\(([^)]*)\)', s).group(1).split()]


W = os.path.join(case, t, 'water')
S = os.path.join(case, t, 'tube')
# wetted area per volume of the water structure (uniform in this case)
pp = open(os.path.join(case, 'constant/water/phaseProperties')).read()
a = float(re.search(r'volumetricArea\s+([0-9.eE+-]+)\s*;', pp).group(1))
Vw = internal(os.path.join(W, 'V'))
qs = internal(os.path.join(W, 'heatFlux.structure'))
n = len(Vw)
iA = [a]*n
Qwater = sum(q*a*v for q, a, v in zip(qs, iA, Vw))
Q = internal(os.path.join(S, 'Q'))
Vt = internal(os.path.join(S, 'V'))
Qgen = sum((Q if isinstance(Q, float) else Q[i])*v for i, v in enumerate(Vt))

Ts = internal(os.path.join(W, 'T.fixedPower'))
Cw = internal(os.path.join(W, 'C'))
Tf = patch(os.path.join(S, 'T'), 'inner')
Cf = patch(os.path.join(S, 'C'), 'inner', 'vector')
zc = [c[2] for c in Cw]
# nearest water cell (along the axis) of each face
sums, cnt = [0.0]*n, [0]*n
for T, c in zip(Tf, Cf):
    k = min(range(n), key=lambda i: abs(zc[i] - c[2]))
    sums[k] += T
    cnt[k] += 1
dTwall = max(abs(sums[i]/cnt[i] - Ts[i]) for i in range(n) if cnt[i])

tp = os.path.join(case, 'constant/water/thermophysicalProperties.liquid')
cpC, muC, kC = (coeffs(tp, x) for x in ('CpCoeffs', 'muCoeffs', 'kappaCoeffs'))
Tl = internal(os.path.join(W, 'T.liquid'))
Re = internal(os.path.join(W, 'Re.liquid.structure'))
htc = internal(os.path.join(W, 'htc.liquid.structure'))
D = 0.008
ratio = [h/(0.023*r**0.8*(poly(cpC, T)*poly(muC, T)/poly(kC, T))**0.4*poly(kC, T)/D)
         for h, r, T in zip(htc, Re, Tl)]
dDB = max(abs(x - 1) for x in ratio)

checks = [
    ('energy balance |Qwater/Qgen - 1|', abs(Qwater/Qgen - 1), 1e-3),
    ('wall temperature |Tface - Ts| [K]', dTwall, 1e-3),
    ('Dittus-Boelter |htc/hDB - 1|', dDB, 1e-6),
]
ok = True
print(f'time {t}: Qgen {Qgen:.6g} W, Qwater {Qwater:.6g} W')
for name, val, tol in checks:
    res = 'PASS' if val <= tol else 'FAIL'
    ok &= (res == 'PASS')
    print(f'{name}: {val:.3e} (tolerance {tol:g}) {res}')
sys.exit(0 if ok else 1)
