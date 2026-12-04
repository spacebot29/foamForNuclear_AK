# Uniform heating of fuel and clad with a friction coefficient so large that
# the fuel and the clad stay stuck, and with no friction at all.
from makeCase import Rod, uniformRamp

NAME = "1_fullStick"
SLICES = [5, 10, 20]
NSTEPS = 10             # heating steps (after one flat step)
VARIANTS = {"mu10": {"mu": 10.0}, "mu0": {"mu": 0.0}}
TOL = {"T": 1e-3, "eps": 5e-3, "p": 1e-2}
CONTACT = True          # contact in every slice and step
PLOT_STEPS = (3, 6, 11)


def rod(N, **options):
    return Rod(N=N, **options)


def temperatures(N):
    """Fuel and clad at the same temperature: one flat step at 293 K, then
    NSTEPS steps up to 593 K; entry 0 is the initial state."""
    return uniformRamp(N, NSTEPS)
