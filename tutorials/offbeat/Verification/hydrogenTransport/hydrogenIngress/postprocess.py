#!/usr/bin/env python3

from matplotlib import pyplot
import numpy as np
import os
import glob
import pandas

def is_float(s):
    try:
        v = float(s)
    except:
        return False
    
    return True


def readLine(timeName):
    """Distance and sampled fields on the line; the field order is the one in
    the file name (ESI sorts the fields alphabetically)."""
    path = glob.glob(f'postProcessing/graphs/{timeName}/line_*.xy')[0]
    names = os.path.basename(path)[len('line_'):-len('.xy')].split('_')
    data = np.loadtxt(path).T
    return data[0], dict(zip(names, data[1:]))


# Plots of concentration profiles
root = 'postProcessing/graphs'
subdirs = [f.name for f in os.scandir(root) if f.is_dir() and is_float(f.name)]
timeNames = sorted(subdirs, key=lambda x: float(x))

for timeName in timeNames:
    print(f'Creating plot for t={timeName}s')
    x, f = readLine(timeName)
    T, Css, Cpp, Ctot, TSSp, TSSd = (f[n] for n in ['T', 'Css', 'Cpp', 'Ctot', 'TSSp', 'TSSd'])
    x *= 1000

    pyplot.plot(x, Cpp, label='$C_{pp}$')
    pyplot.plot(x, Css, label='$C_{ss}$')
    pyplot.plot(x, Ctot, label='$C_{tot}$')
    pyplot.plot(x, TSSp, 'k--', label='$T_{ssp}$')
    pyplot.plot(x, TSSd, 'k', label='$T_{ssd}$')
    pyplot.ylabel('C (wt.ppm)')
    pyplot.xlabel('x (mm)')
    pyplot.legend()
    pyplot.tight_layout()
    pyplot.savefig(f'postProcessing/graphs/C_{timeName}.png', dpi=300)

    # The last profile is shown in the README
    if timeName == timeNames[-1]:
        pyplot.savefig('C_profile.png', dpi=150)

    pyplot.close()


# Time-dependent plot of volume-average contrations
data1 = pandas.read_csv('postProcessing/average/0/volFieldValue.dat', skiprows=3, sep='\t')
t = data1['# Time        '].to_numpy()
Css = data1['volAverage(Css)'].to_numpy()
Cpp = data1['volAverage(Cpp)'].to_numpy()

# Mass balance: the fixed ingress rate gives a linear rise to 200 wt.ppm at
# 1000 days
CtotRef = 200.0*t/1000.0

pyplot.plot(t, Css, label='Css')
pyplot.plot(t, Cpp, label='Cpp')
pyplot.plot(t, Css+Cpp, label='Ctot')
pyplot.plot(t, CtotRef, 'k--', label='Ctot, mass balance')
pyplot.ylabel('C (wt.ppm)')
pyplot.xlabel('Time (day)')
pyplot.legend()
pyplot.tight_layout()
pyplot.savefig(f'timePlot.png', dpi=300)
pyplot.close()
