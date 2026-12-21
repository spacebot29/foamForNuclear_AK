#!/usr/bin/env python3
"""Makes the twelve runs of PSBT test series 1 of series1.dat (12 of the 16;
see the README) in <run folder>/<run>, each a
copy of the tutorial 1D_PSBT_SC/Phase_Ex1_12223 (run 1.2223 of the series)
with the conditions of series1.dat: outlet pressure, inlet temperature,
inlet velocity G/rho_l(T_in) with the liquid density of the tutorial, power
density scaled with the test power, vapour molar mass, end time 3 s.
usage: setup.py <tutorial> <run folder>"""
import os
import re
import shutil
import sys

tutorial, out = sys.argv[1], sys.argv[2]
P_BASE, T_BASE, U_BASE, Q_BASE = '14719781.65', '592.75', '4.467092221', '1943301220'
POWER_BASE = 69.8  # kW, test power of run 1.2223, for which Q_BASE is set


def rho_l(T):
    """Liquid density of the tutorial (thermophysicalProperties.liquid)."""
    return -5.387953e3 + 2.3257e1*T - 2.197e-2*T*T


FILES = ['0/fluidRegion/T.liquid', '0/fluidRegion/T.vapour',
         '0/fluidRegion/p_rgh', '0/fluidRegion/U.liquid',
         'constant/fluidRegion/phaseProperties',
         'constant/fluidRegion/thermophysicalProperties.liquid',
         'constant/fluidRegion/thermophysicalProperties.vapour',
         'system/controlDict']

assert abs(10.91e6/3600/rho_l(592.75) - float(U_BASE)) < 1e-6
runs = [l.split() for l in open('series1.dat')
        if l.strip() and not l.startswith('#')]
for run, p, G, power, Tin, void, W in runs:
    d = os.path.join(out, run)
    shutil.copytree(tutorial, d, ignore=shutil.ignore_patterns(
        '[0-9].[0-9]*', '[1-9]*', 'log.*', '*.dat', '*.out', 'processor*'))
    T = float(Tin) + 273.15
    values = {P_BASE: f'{float(p)*98066.5:.2f}', T_BASE: f'{T:.2f}',
              U_BASE: f'{float(G)*1e6/3600/rho_l(T):.9g}',
              Q_BASE: f'{float(Q_BASE)*float(power)/POWER_BASE:.10g}'}
    found = set()
    for f in FILES:
        path = os.path.join(d, f)
        s = open(path).read()
        for a, b in values.items():
            if a in s:
                s = s.replace(a, b)
                found.add(a)
        if f.endswith('thermophysicalProperties.vapour'):
            s, n = re.subn(r'molWeight(\s+)[0-9.]+;',
                           lambda m: f'molWeight{m.group(1)}{W};', s)
            assert n == 1, (path, 'molWeight')
        if f == 'system/controlDict':
            s, n1 = re.subn(r'\nendTime\s+[^;]+;', '\nendTime         3;', s)
            s, n2 = re.subn(r'\nwriteInterval\s+[^;]+;',
                            '\nwriteInterval   1;', s)
            assert n1 == 1 and n2 == 1, (path, 'endTime/writeInterval')
        open(path, 'w').write(s)
    assert found == set(values), (d, 'not found: ', set(values) - found)
print(f'{len(runs)} runs in {out}')
