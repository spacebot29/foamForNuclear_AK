"""
Reference oxide thickness and interface temperature for the
kineticsModels_lowT_01 case.

Integrates the same equations as ZircaloyOuterCorrosion for a slab with a
fixed heat flux q on the left and a fixed temperature Tb on the right
(oxide outer surface):

- oxide conductivity from the Kingery (older MATPRO ZOTCON) fit, evaluated at Tb;
- oxide layer HTC corrected for the consumed metal (Pilling-Bedworth 1.56):
  alpha_ox = 1/(d/kox - d/(1.56 kMetal)), d = average of old and new thickness;
- metal/oxide interface temperature Ti = Tb + q/alpha_ox;
- low temperature kinetics as in EPRI_KWU_CE.C, EPRI_SLI.C and MATPRO_CORROS.C.

EPRI-SLI uses the heat flux q through the oxide; the hydrogen effect is not
included (H = 0), as in the code.
"""

import math

Tb = 620.0          # K, oxide outer surface temperature
kMetal = 21.5       # W/m/K
phi = 1e13          # fast flux
Rpb = 1.56          # Pilling-Bedworth ratio
endTime = 1000.0    # days

# EPRI-SLI parameters of constant/solverDict
Li = 2.2
Sn = 1.5
Fe = 0.0


def EPRI_KWU_CE(S0, Ti, q, dt):
    C1 = 1e-18*6.3e9
    C2 = 1e-6*(8.04e7 + 2.59e8*pow(7.46e-15*phi, 0.24))
    k1 = C1*math.exp(-32289/1.9872/Ti)
    k2 = C2*math.exp(-27354/1.9872/Ti)
    Strans = 21.4*math.exp(-10763/1.9872/Ti - 0.0117*Ti)
    return cubicLinear(S0, dt, k1, k2, Strans, k1)


def MATPRO_CORROS(A):
    def model(S0, Ti, q, dt):
        k1 = 4.976e-9*A*math.exp(-15660/Ti)
        k2 = 82.88*A*math.exp(-14080/Ti)
        Strans = 7.749e-6*math.exp(-790.0/Ti)
        return cubicLinear(S0, dt, k1, k2, Strans, k1)
    return model


def EPRI_SLI(S0, Ti, q, dt):
    R = 1.987
    QA = q
    C1 = 1e-18*5.867e10
    C2 = 1e-6*7.619e6
    Q1R = 33662.7/R
    Q2R = 24825/R
    FLi1 = math.exp(0.65*(0.12*Li - 23.0*Li/Tb))
    FLi2 = math.exp(0.65*(0.17*Li - 20.4*Li/Tb))
    FFe = 2e-2*Fe
    FSn = min(1.25*(Sn - 1.38) + 1, 0.75*(Sn - 1.38) + 1)
    Fphi = 1.2e-4*pow(phi, 0.24)
    FQA = 1 + 8.81e-8*QA
    k1 = C1*FLi1*(1 + FFe)*math.exp(-Q1R/Ti)
    k2 = C2*FLi2*FSn*FQA*(1 + FFe + Fphi)*math.exp(-Q2R/Ti)
    return cubicLinear(S0, dt, k1, k2, 2e-6, k1)


def cubicLinear(S0, dt, k1, k2, Strans, k1Trans):
    if S0 < Strans:
        dtTrans = (Strans**3 - S0**3)/k1Trans

        if dtTrans >= dt:
            return (k1*dt + S0**3)**(1.0/3.0)

        return Strans + k2*(dt - dtTrans)

    return S0 + k2*dt


models = \
{
    "MATPRO-CORROS-PWR": MATPRO_CORROS(1.203e2*math.exp(-7.118e-3*Tb)),
    "MATPRO-CORROS-BWR": MATPRO_CORROS(4.84e5*math.exp(-1.945e-2*Tb)),
    "EPRI-KWU-CE": EPRI_KWU_CE,
    "EPRI-SLI": EPRI_SLI,
}


def oxide(model, q, dt=0.01):
    """Interface temperature (K) and oxide thickness (m) at endTime."""

    kox = 1.9599 - (2.41e-4 - (6.43e-7 - 1.946e-10*Tb)*Tb)*Tb
    kinetics = models[model]

    t = 0.0
    S = 0.0
    Ti = Tb

    while t < endTime - 1e-9:
        t += dt

        # Fixed-point iterations on the new thickness
        S0 = S
        for i in range(100):
            Sprev = S
            d = max(0.5*(S0 + S), 1e-15)
            alphaOx = 1.0/(d/kox - d/(Rpb*kMetal))
            Ti = Tb + q/alphaOx
            S = kinetics(S0, Ti, q, dt)

            if abs(S - Sprev) <= 1e-12*S:
                break

    return Ti, S


if __name__ == "__main__":
    for model in models:
        for Q in [0, 50, 80, 100, 150]:
            Ti, S = oxide(model, Q*1e4)
            print("%s Q=%d W/cm2: Ti = %.3f K, S = %.5e m" % (model, Q, Ti, S))
