#!/usr/bin/env python3
"""Hydrogen profiles along the bar (Css.png, Cpp.png)."""

import glob
import os
import numpy as np
from matplotlib import pyplot


def profile(case, timeName):
    path = glob.glob(f'{case}/postProcessing/graphs/{timeName}/line_*.xy')[0]
    names = os.path.basename(path)[len('line_'):-len('.xy')].split('_')
    data = np.loadtxt(path).T
    return 1e3*data[0], dict(zip(names, data[1:]))


times = ['100000', '300000', '3000000']

for field, label in (('Css', 'Css (wt.ppm)'), ('Cpp', 'Cpp (wt.ppm)')):
    pyplot.figure(figsize=(5, 4))

    for t, c in zip(times, ['C0', 'C1', 'C2']):
        x, f = profile('.', t)
        pyplot.plot(x, f[field], c, label=f'{float(t):g} s, step 1000 s')

    x, f = profile('smallStep', '100000')
    pyplot.plot(x, f[field], 'k--', lw=1, label='1e+05 s, step 10 s')

    if field == 'Css':
        pyplot.plot(x, f['TSSd'], 'k:', lw=1, label='TSSd')

    pyplot.xlabel('x (mm)')
    pyplot.ylabel(label)
    pyplot.legend(framealpha=1)
    pyplot.tight_layout()
    pyplot.savefig(f'{field}.png', dpi=300)
    pyplot.close()
