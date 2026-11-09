"""
Reference oxide thickness for the fixedInterfaceTemperature case.

The cladding temperature is uniform and constant, so the metal/oxide
interface temperature is known and the low temperature kinetics have an
analytic solution: cubic growth up to the transition thickness, then linear
growth. The correlations are those of EpriKwuCe.C and MatproCorros.C.
"""

import math

T = 603.15          # K, interface (and oxide surface) temperature
phi = 1e13          # fast flux
endTime = 800.0     # days


def EPRI_KWU_CE():
    C1 = 1e-18*6.3e9
    C2 = 1e-6*(8.04e7 + 2.59e8*pow(7.46e-15*phi, 0.24))
    k1 = C1*math.exp(-32289/1.9872/T)
    k2 = C2*math.exp(-27354/1.9872/T)
    Strans = 21.4*math.exp(-10763/1.9872/T - 0.0117*T)
    return k1, k2, Strans


def MATPRO_CORROS(A):
    k1 = 4.976e-9*A*math.exp(-15660/T)
    k2 = 82.88*A*math.exp(-14080/T)
    Strans = 7.749e-6*math.exp(-790.0/T)
    return k1, k2, Strans


def oxide(k1, k2, Strans, t=endTime):
    tTrans = Strans**3/k1

    if t <= tTrans:
        return (k1*t)**(1.0/3.0)

    return Strans + k2*(t - tTrans)


models = \
{
    "EpriKwuCe": EPRI_KWU_CE(),
    "MatproCorrosPwr": MATPRO_CORROS(1.203e2*math.exp(-7.118e-3*T)),
    "MatproCorrosBwr": MATPRO_CORROS(4.84e5*math.exp(-1.945e-2*T)),
}

if __name__ == "__main__":
    for name, coeffs in models.items():
        print("%s: %.5e m" % (name, oxide(*coeffs)))
