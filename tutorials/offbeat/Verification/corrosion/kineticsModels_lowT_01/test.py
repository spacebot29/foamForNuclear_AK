# Verification for low temperature oxidation models
# Case from Almarshad, Oregon State University, 1990
import numpy as np
from matplotlib import pyplot
import re
from calculateOxidation import models, oxide

def logFileIter(filename):
    buffer = open(filename, 'r').read()
    for m in re.finditer(r"Time = (\S+) (?:seconds|days)$(.*?)Execution Time",
                         buffer, re.DOTALL | re.MULTILINE):
        t = float(m.group(1))
        buffer2 = m.group(2)
        matches = re.findall(r'Interface temperature: (\S+)$', buffer2, re.MULTILINE)
        Ti = float(matches[-1])
        matches = re.findall(r'Average oxide layer thickness: (\S+)$', buffer2, re.MULTILINE)
        dOxide = float(matches[-1])
        yield (t, Ti, dOxide)

# Reference from calculateOxidation.py (same equations as the code)
refValues = {}
for model in models:
    refValues[model] = {}
    for Q in [0, 50, 80, 100, 150]:
        refValues[model][Q] = oxide(model, Q*1e4)

success = True

for model in ['MATPRO-CORROS-PWR', 'MATPRO-CORROS-BWR', 'EPRI-KWU-CE', 
              'EPRI-SLI']:

    # Plot of interface temperature versus oxide thickness
    pyplot.figure(layout='constrained', figsize=(5,4))
    pyplot.suptitle(f'{model}, T=620 K, Time=1000 days')
    
    for Q in [0, 50, 80, 100, 150]:
        t,Ti,dOxide = np.array(list(logFileIter(f'{model}_Q{Q}.out'))).T
        pyplot.plot(1e6*dOxide, Ti, label=f"$q''={Q}\\ W/cm^2$")
        if not ((np.abs(Ti[-1] - refValues[model][Q][0]) < 1e-1) and
               (np.abs(dOxide[-1]/refValues[model][Q][1] - 1) < 2e-4)):
            success = False
            print(f'{model}: error above tolerance for Q={Q} W/cm2')
    
    pyplot.legend()
    pyplot.xlabel('Oxide Thickness $(\\mu m)$')
    pyplot.ylabel('Oxide-Metal Interface Temperature (K)')
    pyplot.xlim(xmin=0)
    pyplot.savefig(f'heatFluxInfluence_{model}.png', dpi=300)
    
    
    # Time-dependent plot of interface temperature
    pyplot.figure(layout='constrained', figsize=(5,4))
    pyplot.suptitle(f'{model}, T=620 K')
    
    for Q in [0, 50, 80, 100, 150]:
        t,Ti,dOxide = np.array(list(logFileIter(f'{model}_Q{Q}.out'))).T
        pyplot.plot(t, Ti, label=f"$q''={Q}\\ W/cm^2$")
    
    pyplot.ylabel('Oxide-Metal Interface Temperature (K)')
    pyplot.xlabel('Time (days)')
    pyplot.xlim(xmin=0)
    pyplot.legend()
    pyplot.savefig(f"interfaceT_{model}.png", dpi=300)
    
    
    # Time-dependent plot of oxide thickness
    pyplot.figure(layout='constrained', figsize=(5,4))
    pyplot.suptitle(f'{model}, T=620 K')
    for Q in [0, 50, 80, 100, 150]:
        t,Ti,dOxide = np.array(list(logFileIter(f'{model}_Q{Q}.out'))).T
        r = 1e6*np.diff(dOxide)/np.diff(t)
        T = 0.5*(Ti[:-1]+Ti[1:])
        pyplot.plot(t[1:][r<50], 1e6*dOxide[1:][r<50], label=f"$q''={Q}\\ W/cm^2$")
    
    pyplot.xlim(xmin=0)
    pyplot.ylim(ymin=0)
    pyplot.ylabel(r'Oxide Thickness ($\mu$m)')
    pyplot.xlabel('Time (days)')
    pyplot.legend()
    pyplot.savefig(f"dOxide_{model}.png", dpi=300)

# fixedTemperature on the outer surface must give the fixedValue result
t,Ti,dOxide = np.array(list(logFileIter('fixedTemperature_Q150.out'))).T
TiRef, dOxideRef = refValues['MATPRO-CORROS-PWR'][150]
if not ((np.abs(Ti[-1] - TiRef) < 1e-1) and
        (np.abs(dOxide[-1]/dOxideRef - 1) < 2e-4)):
    success = False
    print('fixedTemperature: error above tolerance for Q=150 W/cm2')

if success:
    print('Test passed')
else:
    data = {}
    for model in ['MATPRO-CORROS-PWR', 'MATPRO-CORROS-BWR', 'EPRI-KWU-CE', 
                  'EPRI-SLI']:
        data[model] = {}
        for Q in [0, 50, 80, 100, 150]:
            t,Ti,dOxide = np.array(list(logFileIter(f'{model}_Q{Q}.out'))).T
            data[model][Q] = (Ti[-1], dOxide[-1])
    
    print(data)
    
    print('Test failed')
    exit(1)
