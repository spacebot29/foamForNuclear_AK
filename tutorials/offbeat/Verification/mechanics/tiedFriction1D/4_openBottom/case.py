# Gap open over the lower half of the stack, contact above it. After the
# contact has formed, only the clad of the lower half is heated: the open
# part of the clad grows longer than the fuel inside it and lifts the clad
# of the contact zone. Friction acts only in the contact zone, but the
# movement comes from the open part below it: the contact zone slides from
# its bottom up, its top stays stuck with T = 0. Friction pulls the fuel
# up (tension); a spring preload keeps the fuel column in compression.
from makeCase import Rod, openFirstStep

NAME = "4_openBottom"
SLICES = [4, 10, 20, 40]   # even: the contact zone ends at a slice face
NSTEPS = 10                # heating steps of the lower clad
VARIANTS = {"mu0.3": {"mu": 0.3}}
TOL = {"T": 1e-3, "eps": 5e-3, "p": 1e-2}
PLOT_STEPS = (5, 8, 13)
GAP = 5e-6
P_COOL = 15e6


def contact(res):
    """Lower half never in contact; upper half open in steps 1-2 (no
    coolant pressure), in contact from step 3 on."""
    lower = res["z"] < 0.05
    gap = res["gap"]
    return bool((gap[:, lower] >= 0).all() and (gap[:2, ~lower] >= 0).all()
                and (gap[2:, ~lower] < 0).all())


CONTACT = contact


def rod(N, **options):
    """Steps 1-2 without coolant pressure (gap open, the spring of 2 kN
    compresses the fuel alone), from step 3 on 15 MPa."""
    r = Rod(N=N, gap=GAP, **options)
    r.springModulus = 1e3
    r.springPreCompression = 2.0
    r.pCoolTable = openFirstStep(r, [0.0, 0.0, 0.0] + [P_COOL]*(NSTEPS + 1))
    return r


def temperatures(N):
    """Step 1 at 293 K; step 2: fuel of the upper half and the whole clad to
    443 K, fuel of the lower half stays at 293 K (the coolant pressure of
    step 3 closes the gap only in the upper half); step 3 flat; then NSTEPS
    steps heating the clad of the lower half to 593 K. Entry 0 is the
    initial state."""
    out = [([293.0]*N, [293.0]*N)]*2
    fuel = [293.0 if k < N//2 else 443.0 for k in range(N)]
    out += [(fuel, [443.0]*N)]*2
    for s in range(1, NSTEPS + 1):
        clad = [443.0 + (150.0*s/NSTEPS if k < N//2 else 0.0) for k in range(N)]
        out.append((fuel, clad))
    return out
