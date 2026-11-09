#!/usr/bin/env python3
"""
Checks of the hydrogenUptake case: hydrogen mass balance and regression values of Css and Cpp.
"""

import numpy as np
import pandas

passed = True


def fail(message):
    global passed
    passed = False
    print(message + '  <-- FAILED')


# Volume-average concentrations
data1 = pandas.read_csv('postProcessing/average/0/volFieldValue.dat', skiprows=3, sep='\t')
t = data1['# Time        '].to_numpy()
Css = data1['volAverage(Css)'].to_numpy()
Cpp = data1['volAverage(Cpp)'].to_numpy()

# Reference total concentration from the hydrogen mass balance: the
# oxidePickupFraction condition brings in 4 H atoms for every oxidised Zr atom,
# times the pickup fraction, so the average concentration only depends on the
# final oxide thickness and on the cladding surface-to-volume ratio
pickupFraction = 0.2
MH = 1.00784
MZr = 91.224
rOuter = np.hypot(5.324188977e-3, 0.09293406428e-3)
rInner = np.hypot(4.574303205e-3, 0.07984475945e-3)
oxide = np.loadtxt('postProcessing/probes/0/oxideThickness')[-1, 1]
C_ref = 1e6*4*pickupFraction/1.56*MH/MZr*oxide*2*rOuter/(rOuter**2 - rInner**2)

# Regression values (ESI v2512)
Css_ref = 117.8874
Cpp_ref = 399.7946
Css_final = Css[-1]*1000/t[-1]
Cpp_final = Cpp[-1]*1000/t[-1]
C_final = Css_final + Cpp_final

print(f'Final Css: {Css_final:.5f} wt.ppm')
print(f'Final Cpp: {Cpp_final:.5f} wt.ppm')
print(f'Final total hydrogen concentration: {C_final:.5f} wt.ppm')
print(f'Expected average value: {C_ref:.5f} wt.ppm')
print(f'Average Error: {100*abs(C_final/C_ref - 1):g}%')

if abs(C_final/C_ref - 1) > 1e-3:
    fail(f'Final total concentration should equal {C_ref:.5f} wt.ppm')

if abs(Css_final/Css_ref - 1) > 1e-3:
    fail(f'Final Css should equal {Css_ref} wt.ppm')

if abs(Cpp_final/Cpp_ref - 1) > 1e-3:
    fail(f'Final Cpp should equal {Cpp_ref} wt.ppm')

if passed:
    print('Test passed')
else:
    print('Test failed')
    exit(1)

