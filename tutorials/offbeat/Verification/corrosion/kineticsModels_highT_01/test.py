# Verification for high temperature oxidation models
import numpy as np
from matplotlib import pyplot


passed = True


def check(label, error, tol):
    """Maximum relative error of one model against its rate law."""
    global passed
    ok = error < tol
    passed = passed and ok
    print(f'Max relative error {label}: {error:.3g} (tolerance {tol:g})'
          + ('' if ok else '  <-- FAILED'))

t = 1000
R = 1.987
rho = 0.72

# Reference: the code advances the oxide in steps of dt and, above 673.15 K,
# keeps at each step the larger of the high temperature model and of the low
# temperature model (MATPRO-CORROS-PWR) evaluated at 673.15 K
dt = 100
TLo = 673.15
ALo = 1.203e2*np.exp(-7.118e-3*TLo)
k1Lo = 4.976e-9*ALo*np.exp(-15660/TLo)/86400   # m3/s
k2Lo = 82.88*ALo*np.exp(-14080/TLo)/86400      # m/s
STransLo = 7.749e-6*np.exp(-790/TLo)


def lowT(S0):
    S = (k1Lo*dt + S0**3)**(1.0/3.0)
    dtTrans = (STransLo**3 - S0**3)/k1Lo
    S = np.where(dtTrans > dt, S, STransLo + k2Lo*(dt - dtTrans))
    return np.where(S0 < STransLo, S, S0 + k2Lo*dt)


def parabolicRate(T, A1, Q1R):
    """Rate (m2/s) with Prater-Courtright above 1900 K and interpolation
    between 1800 and 1900 K."""
    A2, Q2R = 2.98116e-3, 28420
    y1 = np.log(A1) - Q1R/1800
    y2 = np.log(A2) - Q2R/1900
    QiR = (y1 - y2)/(1/1900 - 1/1800)
    Ai = np.exp(y1 + QiR/1800)
    return np.where(T < 1800, A1*np.exp(-Q1R/T),
           np.where(T < 1900, Ai*np.exp(-QiR/T), A2*np.exp(-Q2R/T)))


def reference(K):
    S = np.zeros_like(K)
    for i in range(int(round(t/dt))):
        S = np.maximum(lowT(S), np.sqrt(K*dt + S**2))
    return S

#Baker/Just
T = np.linspace(700, 2500, 100)
dOxide = 1e6*np.sqrt(1.883e-4*t*np.exp(-45500/R/T))
pyplot.plot(1e4/T, dOxide, 'b', label='Baker-Just')

T1, dOxide1 = np.loadtxt('Baker-Just.out').T
dOxide1 *= 1e6
pyplot.plot(1e4/T1, dOxide1, 'bx', mfc="none", label='OFFBEAT', markevery=3)

# Cathcart Pawel
T = np.linspace(700, 1900, 10)
dOxide = 1e6*np.sqrt(2*1.12569e-6*np.exp(-18062/T)*t)
pyplot.plot(1e4/T, dOxide, 'r', label='Cathcart-Pawel')

# Prater-Courtright
T = np.linspace(1800, 2500, 10)
dOxide = 1e6*np.sqrt(2.98116e-3*t*np.exp(-28420/T))
pyplot.plot(1e4/T, dOxide, 'r--', label='Prater-Courtright')

T2, dOxide2 = np.loadtxt('Cathcart-Pawel-Prater-Courtright.out').T
dOxide2 *= 1e6
pyplot.plot(1e4/T2, dOxide2, 'ro', mfc="none", label='OFFBEAT', markevery=(1,3))

# Leistikow
T = np.linspace(700, 1900, 10)
dOxide = 1e6*np.sqrt(7.82e-6*t*np.exp(-20214/T))
pyplot.plot(1e4/T, dOxide, 'g--', label='Leistikow')

T3, dOxide3 = np.loadtxt('Leistikov-Prater-Courtright.out').T
dOxide3 *= 1e6
pyplot.plot(1e4/T3, dOxide3, 'gd', mfc="none", label='OFFBEAT', markevery=(2,3))

pyplot.semilogy()
pyplot.xlabel(r"10'000/T $\left(\frac{10^4}{K}\right)$")
pyplot.ylabel('Oxide Thickness (um)')
pyplot.legend()
pyplot.savefig('dOxide.png', dpi=300)

e1 = 1 - dOxide1/(1e6*reference(1.883e-4*np.exp(-45500/R/T1)))
check('Baker-Just', np.max(np.abs(e1)), 1e-3)

e2 = 1 - dOxide2/(1e6*reference(parabolicRate(T2, 2*1.12569e-6, 18062)))
check('Cathcart-Pawel', np.max(np.abs(e2)), 1e-3)

e3 = 1 - dOxide3/(1e6*reference(parabolicRate(T3, 7.82e-6, 20214)))
check('Leistikow', np.max(np.abs(e3)), 1e-3)

if passed:
    print('Test passed')
else:
    print('Test failed')
    exit(1)
