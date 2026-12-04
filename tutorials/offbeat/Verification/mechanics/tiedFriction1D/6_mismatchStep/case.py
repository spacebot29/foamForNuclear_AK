# Mismatch only in the lower half of the stack: fuel and clad of the lower
# half are heated, the upper half stays at 293 K. Contact everywhere. The
# fuel movement at a height sums the mismatch of all slices below it, so
# the slip zone lies around the step of the mismatch, not only below it,
# and the top of the stack stays stuck with T = 0.
from makeCase import Rod

NAME = "6_mismatchStep"
SLICES = [4, 10, 20, 40]   # even: the step lies at a slice face
NSTEPS = 10                # heating steps (after one flat step)
VARIANTS = {"mu0.07": {"mu": 0.07}}
TOL = {"T": 1e-3, "eps": 5e-3, "p": 1e-2}
PLOT_STEPS = (3, 6, 11)


def contact(res):
    """In contact everywhere at every step."""
    return bool((res["gap"] < 0).all())


CONTACT = contact


def rod(N, **options):
    return Rod(N=N, **options)


def temperatures(N):
    """One flat step at 293 K, then NSTEPS steps: fuel and clad of the lower
    half to 443 K, the upper half stays at 293 K; entry 0 is the initial
    state."""
    out = []
    for s in range(NSTEPS + 2):
        f = max(0, s - 1)/NSTEPS
        T = [293 + (150*f if k < N//2 else 0.0) for k in range(N)]
        out.append((T, list(T)))
    return out
