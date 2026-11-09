#!/usr/bin/env python3
"""
Figures of the hydrideReorientation case:
- radial hydride fraction against hoop stress at the end of the first cooling
  (22200 s) and at the end (46200 s), with the Desquines law;
- temperature, hydrides and radial hydrides in the 45-degree probe cell.
"""

import re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

R = 8.31446
TSSd0, Qd = 66000.0, 32144.0


def read_internal(time, name):
    s = open(f'{time}/{name}').read()
    m = re.search(r'internalField\s+nonuniform\s+List<\w+>\s*(\d+)\s*\(', s)
    n = int(m.group(1))
    rows = re.findall(r'^\(?([-+0-9.eE ]+)\)?$', s[m.end():], re.M)[:n]
    return np.array([[float(v) for v in r.split()] for r in rows]).squeeze()


def probe(name):
    lines = open(f'postProcessing/samples/0/{name}').read().split('\n')
    rows = [l.replace('(', ' ').replace(')', ' ').split()
            for l in lines if l.strip() and not l.startswith('#')]
    return np.array(rows, dtype=float).T


def reference(sigma, T, Cpp, Ctot):
    """Radial hydrides (wt.ppm) after each step for hoop stress sigma (MPa)."""
    RH = np.zeros_like(T)
    rh, Cpp0 = 0.0, 0.0
    for k in range(len(T)):
        dC = Cpp[k] - Cpp0
        if dC < 0:
            rh += dC*(rh/Cpp0 if Cpp0 > 0 else 0)
        elif dC > 0 and sigma > 0:
            s100 = 65*(1 - np.exp(-Ctot[k]/65)) + 110
            Ttssd = Qd/(R*np.log(TSSd0/Ctot[k])) - 273.15
            s0 = 0.02*Ctot[k] - 0.3862*min(T[k] - 273.15, Ttssd) + 186.9
            f = 1 if sigma > s100 else 0 if sigma < s0 \
                else (sigma - s0)/(s100 - s0)
            rh += f*dC
        RH[k] = max(rh, 0)
        Cpp0 = Cpp[k]
    return RH


t, T = probe('T')
Cpp = probe('Cpp')[1]
Ctot = Cpp + probe('Css')[1]
RHProbe = probe('radialHydrides')[1]

sigma = read_internal('46200', 'sigmaCyl')[:, 3]/1e6
sGrid = np.linspace(0, 300, 301)

fig, ax = plt.subplots(figsize=(6, 4.5))
for time, color, label in [('22200', 'C0', 'end of first cooling (22200 s)'),
                           ('46200', 'C3', 'after reheat and second cooling (46200 s)')]:
    k = np.argmin(np.abs(t - float(time)))
    ref = np.array([reference(s, T, Cpp, Ctot)[k] for s in sGrid])/Cpp[k]
    ax.plot(sGrid, ref, '-', color=color, label=f'Desquines law, {label}')
    ax.plot(sigma, read_internal(time, 'fracRHy'), 'o', color=color,
            mfc='none', label=f'OFFBEAT cells, {label}')
ax.set_xlabel('Hoop stress (MPa)')
ax.set_ylabel('Radial hydride fraction (-)')
ax.set_xlim(0, 300)
ax.grid(alpha=0.3)
ax.legend(fontsize=7, loc='upper left')
fig.tight_layout()
fig.savefig('fracRHy.png', dpi=150)

fig, ax1 = plt.subplots(figsize=(6, 4.5))
ax1.plot(t/3600, Cpp, 'C0-', label='hydrides Cpp')
ax1.plot(t/3600, RHProbe, 'C3-', label='radial hydrides (OFFBEAT)')
ax1.set_xlabel('Time (h)')
ax1.set_ylabel('Concentration (wt.ppm)')
ax1.grid(alpha=0.3)
ax2 = ax1.twinx()
ax2.plot(t/3600, T, 'k--', lw=1, label='temperature')
ax2.set_ylabel('Temperature (K)')
lines = ax1.get_lines() + ax2.get_lines()
ax1.legend(lines, [l.get_label() for l in lines], fontsize=8, loc='upper left')
ax1.set_title('Probe cell at 45 degrees (hoop stress 150 MPa)', fontsize=10)
fig.tight_layout()
fig.savefig('history.png', dpi=150)
