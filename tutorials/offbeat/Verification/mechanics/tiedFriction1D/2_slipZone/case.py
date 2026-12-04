# Uniform heating of fuel and clad with a finite friction coefficient: the
# fuel and the clad stay stuck near the bottom plug and slide at the top of
# the stack, over a length that grows with the heating.
from makeCase import Rod, uniformRamp

NAME = "2_slipZone"
SLICES = [5, 10, 20, 40]
NSTEPS = 10             # heating steps (after one flat step)
# Same case with other relaxation: the result must not depend on it
VARIANTS = {
    "mu0.07": {"mu": 0.07},
    "mu0.07_relax0.5": {"mu": 0.07, "relax": 0.5},
}
TOL = {"T": 1e-3, "eps": 5e-3, "p": 1e-2}
CONTACT = True
PLOT_STEPS = (3, 6, 11)


def rod(N, **options):
    return Rod(N=N, **options)


def temperatures(N):
    """Fuel and clad at the same temperature: one flat step at 293 K, then
    NSTEPS steps up to 593 K; entry 0 is the initial state."""
    return uniformRamp(N, NSTEPS)
