# Heating, cooling, reheating and heating to twice the first rise: the slip
# zone at the top of the stack reverses on cooling (Masing rule). A spring
# preload applied before the gap closes keeps the fuel column in compression.
from makeCase import Rod, cycle, coolantForContact, openFirstStep

NAME = "5_loadUnload"
SLICES = [5, 10, 20, 40]
LEVELS = (1, 0, 1, 2, 0.5)  # temperature rise in units of 150 K
P_CONTACT = 16e6            # held contact pressure (rigid Lame) [Pa]
P_COOL = 15e6               # constant coolant pressure [Pa]
# Contact pressure held constant by the coolant pressure (Masing pattern),
# and constant coolant pressure (contact pressure follows the temperature)
VARIANTS = {
    "pConstant": {"mu": 0.07, "pressure": "constant"},
    "pThermal": {"mu": 0.07, "pressure": "thermal"},
}
TOL = {"T": 1e-3, "eps": 5e-3, "p": 1e-2}
PLOT_STEPS = (12, 22, 42, 52)


def contact(res):
    """Gap open in the first step (spring preload), closed afterwards."""
    return bool((res["gap"][0] >= 0).all() and (res["gap"][1:] < 0).all())


CONTACT = contact


def rod(N, pressure="constant", spring=True, **options):
    """Step 1: no coolant pressure, gap open, the spring preload (1 kN)
    compresses the fuel alone; from step 2 the coolant pressure closes the
    gap."""
    r = Rod(N=N, **options)
    if spring:
        r.springModulus = 1e3
        r.springPreCompression = 1.0

    T = temperatures(N)
    if pressure == "constant":
        pCool = coolantForContact(r, T, P_CONTACT)
    else:
        pCool = [P_COOL]*len(T)

    r.pCoolTable = openFirstStep(r, pCool)
    return r


def temperatures(N):
    """Fuel and clad at the same temperature: two flat steps at 293 K, then
    10 steps per phase through LEVELS; entry 0 is the initial state."""
    return cycle(N, LEVELS)
