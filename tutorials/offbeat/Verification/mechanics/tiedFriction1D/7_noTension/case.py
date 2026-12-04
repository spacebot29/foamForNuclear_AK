# The load history of loadUnload without the spring preload: on cooling the
# friction pulls the top of the fuel column. Stacked pellets carry no
# tension (fuelColumnTension false, the default); with fuelColumnTension
# true the column is treated as one bar that carries tension.
from makeCase import Rod, cycle, coolantForContact, openFirstStep

NAME = "7_noTension"
SLICES = [5, 10, 20, 40]
LEVELS = (1, 0, 1, 2, 0.5)  # temperature rise in units of 150 K
P_CONTACT = 16e6            # held contact pressure (rigid Lame) [Pa]
VARIANTS = {
    "noTension": {"mu": 0.07, "fuelColumnTension": False},
    "tension": {"mu": 0.07, "fuelColumnTension": True},
}
TOL = {"T": 1e-3, "eps": 5e-3, "p": 1e-2}
PLOT_STEPS = (12, 22, 42, 52)


def contact(res):
    """Gap open in the first step, closed afterwards."""
    return bool((res["gap"][0] >= 0).all() and (res["gap"][1:] < 0).all())


CONTACT = contact


def rod(N, **options):
    """Same coolant pressure as loadUnload (none in step 1, then the one that
    holds the contact pressure), no spring."""
    r = Rod(N=N, **options)
    r.pCoolTable = openFirstStep(r, coolantForContact(r, temperatures(N),
                                                      P_CONTACT))
    return r


def temperatures(N):
    """Fuel and clad at the same temperature: two flat steps at 293 K, then
    10 steps per phase through LEVELS; entry 0 is the initial state."""
    return cycle(N, LEVELS)
