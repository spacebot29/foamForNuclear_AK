# Contact over the lower half of the stack only: the lower half of the fuel
# is heated with the clad and closes the gap, the upper half stays cooler and
# the gap stays open there. No friction in the open part (T = 0 from the
# top), friction builds up only in the contact zone.
from makeCase import Rod

NAME = "3_contactBottom"
SLICES = [4, 10, 20, 40]   # even: the contact zone ends at a slice face
NSTEPS = 10                # heating steps (after one flat step)
VARIANTS = {"mu0.15": {"mu": 0.15}}
TOL = {"T": 1e-3, "eps": 5e-3, "p": 1e-2}
PLOT_STEPS = (3, 6, 11)
GAP = 5e-6                 # open under the coolant pressure at 293 K


def contact(res):
    """Upper half never in contact, lower half in contact at the end."""
    upper = res["z"] > 0.05
    gap = res["gap"]
    return bool((gap[:, upper] >= 0).all() and (gap[-1, ~upper] < 0).all())


CONTACT = contact


def rod(N, **options):
    return Rod(N=N, gap=GAP, **options)


def temperatures(N):
    """One flat step at 293 K, then NSTEPS steps: the clad and the lower half
    of the fuel to 593 K, the upper half of the fuel to 443 K; entry 0 is the
    initial state."""
    out = []
    for s in range(NSTEPS + 2):
        f = max(0, s - 1)/NSTEPS
        fuel = [293 + (300 if k < N//2 else 150)*f for k in range(N)]
        out.append((fuel, [293 + 300*f]*N))
    return out
