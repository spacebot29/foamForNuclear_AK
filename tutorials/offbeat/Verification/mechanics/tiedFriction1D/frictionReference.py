#!/usr/bin/env python3
"""
Reference solutions for the tied fuel-clad friction of the 1.5D
modifiedPlaneStrain model (rheologyByMaterial, frictionModel tied).

Notation (one value per fuel slice, slices ordered from the top of the stack
down; the stack stands on the bottom plug):
  T_j    axial force moved by friction from the fuel to the clad above the
         centre of slice j (T < 0: friction compresses the fuel)
  S_j    stick value: the T that gives fuel and clad of slice j the same
         axial strain increment in the step
  C_j    1/(A k)_fuel + 1/(A k)_clad: fuel-clad strain mismatch per newton
  h_j    slice height
  cap_j  friction capacity of slice j: mu*contact pressure*2 pi r*h (0 if open)
  U_j    optional upper bound T_j <= U_j (no tension in the pellet stack:
         U_j = -(spring + gas force on the fuel))

Coulomb friction with the contact pressure given: the strain mismatch
increment of slice j is m_j = C_j*(T_j - S_j); the fuel moves relative to the
clad at the top face of slice j by ds_j = sum over slices k >= j (below) of
h_k*m_k. Between neighbouring slice centres T may change by at most the
capacity between them, c_j = (cap_j-1 + cap_j)/2 (c_1 = cap_1/2 at the top,
where T = 0). Where the change is below that limit the fuel does not move
(ds = 0); where it is at the limit, friction acts against the movement.
This is the minimum of sum 1/2*h_j*C_j*(T_j - S_j)^2 under the limits;
coulomb_exact() solves it exactly.

sweep_offbeat() is a simpler top-down sweep that judges each face by the slices
above it only, for comparison: it is the Coulomb solution only where the
contact pressure does not fall. The C++ code (rheologyByMaterial.C,
coulombFrictionForce) solves the same problem as coulomb_exact().

Run this file to execute the self-tests.
"""

import numpy as np


# ---------------------------------------------------------------------------
# Exact discrete solution
# ---------------------------------------------------------------------------

def segment_capacity(cap):
    """Capacity between slice centres: half of each slice on either side."""
    cap = np.asarray(cap, dtype=float)
    above = np.concatenate([[0.0], cap[:-1]])
    return 0.5*(above + cap)


def _argmin(seg):
    """Minimum point of a convex function given by its derivative D, stored
    as linear pieces (left end, right end, D at left end, slope)."""
    xl, xr, d0, k = seg
    dr = d0 + k*(xr - xl)

    # First piece where D reaches zero, at its left end or inside it
    hit = (d0 >= 0) | (dr >= 0)
    if not hit.any():
        return xr[-1]

    i = np.argmax(hit)
    if d0[i] >= 0:
        return xl[i]
    return xl[i] - d0[i]/k[i]


def _spread(seg, c):
    """min over |t - u| <= c of V(u): the part of V left of its minimum moves
    left by c, the right part right by c, and a flat piece fills the gap."""
    if c <= 0:
        return seg

    xl, xr, d0, k = seg
    u = _argmin(seg)

    # Left pieces (x < u) and right pieces (x > u), split at u
    L = xl < u
    R = xr > u

    lxl = xl[L]
    lxr = np.minimum(xr[L], u)
    ld0 = d0[L]
    lk = k[L]

    rxl = np.maximum(xl[R], u)
    rxr = xr[R]
    rd0 = d0[R] + k[R]*(rxl - xl[R])
    rk = k[R]

    xl = np.concatenate([lxl - c, [u - c], rxl + c])
    xr = np.concatenate([lxr - c, [u + c], rxr + c])
    d0 = np.concatenate([ld0, [0.0], rd0])
    k = np.concatenate([lk, [0.0], rk])

    return (xl, xr, d0, k)


def _restrict(seg, U):
    """Restrict the domain to t <= U."""
    xl, xr, d0, k = seg

    keep = xl <= U
    if not keep.any():
        raise ValueError("no feasible T: upper bound below the reachable range")

    xl, xr, d0, k = xl[keep], np.minimum(xr[keep], U), d0[keep], k[keep]

    # Drop pieces of zero length unless only a point is left
    pos = xr > xl
    if pos.any():
        xl, xr, d0, k = xl[pos], xr[pos], d0[pos], k[pos]
    else:
        xl, xr, d0, k = xl[:1], xr[:1], d0[:1], k[:1]

    return (xl, xr, d0, k)


def coulomb_exact(S, w, c, U=None):
    """Exact T: minimise sum 1/2*w_j*(T_j - S_j)^2 with |T_j - T_j-1| <= c_j,
    T_0 = 0 above the top slice, and T_j <= U_j if U is given.

    Solved by one pass down the stack (dynamic programming on the convex
    function of the slice force) and one pass back up; w = h*C.
    """
    S = np.asarray(S, dtype=float)
    w = np.asarray(w, dtype=float)
    c = np.asarray(c, dtype=float)
    n = len(S)

    # V_0: only T_0 = 0 is allowed
    seg = (np.zeros(1), np.zeros(1), np.zeros(1), np.zeros(1))

    uPrev = np.zeros(n)

    for j in range(n):
        uPrev[j] = _argmin(seg)

        seg = _spread(seg, c[j])

        xl, xr, d0, k = seg
        seg = (xl, xr, d0 + w[j]*(xl - S[j]), k + w[j])

        if U is not None:
            seg = _restrict(seg, U[j])
        else:
            seg = _restrict(seg, np.inf)

    # Back up the stack: each centre takes its best value within reach of the
    # one below
    T = np.zeros(n)
    T[-1] = _argmin(seg)

    for j in range(n - 1, 0, -1):
        T[j - 1] = np.clip(uPrev[j], T[j] - c[j], T[j] + c[j])

    return T


def slip(T, S, w):
    """Fuel movement relative to the clad at the top face of each slice
    (sum of h*m from the stack bottom); > 0: fuel moves up."""
    hm = np.asarray(w)*(np.asarray(T) - np.asarray(S))
    return np.cumsum(hm[::-1])[::-1]


def sweep_offbeat(S, c, U=None):
    """Top-down sweep: T follows the stick value, with the
    change between neighbouring centres limited by the capacity."""
    S = np.asarray(S, dtype=float)
    T = np.zeros(len(S))
    TAbove = 0.0

    for j in range(len(S)):
        step = np.clip(S[j] - TAbove, -c[j], c[j])
        if U is not None:
            step = min(step, U[j] - TAbove)
        T[j] = TAbove + step
        TAbove = T[j]

    return T


# ---------------------------------------------------------------------------
# Load history
# ---------------------------------------------------------------------------

class History:
    """Step-by-step Coulomb solution. Each step gets the stick value for the
    TOTAL strains (S), the compliance C, the slice capacities, the slice
    heights and optionally the upper bound U; the state kept between steps is
    the fuel-clad strain mismatch of each slice (zero at the start: the strain
    fields of the case start at zero, also under a load)."""

    def __init__(self, n, method="exact"):
        self.T = np.zeros(n)
        self.mismatch = np.zeros(n)     # strains start at zero
        self.method = method
        self.slip = np.zeros(n)

    def step(self, S, C, cap, h, U=None):
        S = np.asarray(S, dtype=float)
        C = np.asarray(C, dtype=float)

        # Stick value of the increment: same strain change as last step
        SInc = S + self.mismatch/C

        w = np.asarray(h)*C
        c = segment_capacity(cap)

        if self.method == "exact":
            self.T = coulomb_exact(SInc, w, c, U)
        else:
            self.T = sweep_offbeat(SInc, c, U)

        self.mismatch = C*(self.T - S)
        self.slip = slip(self.T, SInc, w)

        return self.T.copy()


def stick_value(EAf, EAc, freeStrainF, freeStrainC, extF, extC):
    """Total stick value from the slice data: the T that makes the fuel and
    clad axial strains equal (fuel strain (extF + T)/EAf + free strain, clad
    strain (extC - T)/EAc + free strain)."""
    C = 1.0/EAf + 1.0/EAc
    S = -(extF/EAf - extC/EAc + freeStrainF - freeStrainC)/C
    return S, C


def contactPressure(Rf, gap, Rco, EF, EC, epsThF, epsThC, pOut):
    """Interface pressure of a solid fuel cylinder in a clad tube, Poisson
    ratio 0, uniform thermal strains epsThF, epsThC, outer pressure pOut
    (exact; 0 if the gap is open). With nu = 0 stress and strain decouple,
    so the axial strain does not matter."""
    Ri = Rf + gap

    # Clad (u = A r + B/r): radial displacement of the inner surface per
    # inner pressure p; sigma_r = E (A - B/r^2 - epsThC)
    def uClad(p):
        B = (pOut - p)/(EC*(1/Rco**2 - 1/Ri**2))
        A = epsThC - p/EC + B/Ri**2
        return A*Ri + B/Ri

    # Contact: Rf*(epsThF - p/EF) = gap + uClad(p); both sides linear in p
    f0 = Rf*epsThF - gap - uClad(0.0)
    slope = Rf/EF + (uClad(1.0) - uClad(0.0))
    p = f0/slope
    return max(p, 0.0)


# ---------------------------------------------------------------------------
# Closed forms (continuous rod, z from the stack bottom, top at L, uniform
# friction capacity q per metre in the contact zone)
# ---------------------------------------------------------------------------

def slipZone(z, S, q, L):
    """Uniform mismatch, one load step: T follows q*(L - z) from the top
    until it reaches the stick value S."""
    return np.sign(S)*np.minimum(abs(S), q*(L - z))


def masingStep(z, TOld, dS, q, L):
    """Uniform change dS of the stick value after a previous state TOld:
    new slip zone from the top, the rest keeps its force plus dS."""
    if dS >= 0:
        return np.minimum(q*(L - z), TOld + dS)
    return np.maximum(-q*(L - z), TOld + dS)


def mismatchStep(z, S, q, L, zStep):
    """Mismatch only below zStep (stick value S there, 0 above), one load
    step: the friction ramp of length |S|/q is centred on zStep."""
    l = abs(S)/q
    a = zStep - 0.5*l
    b = zStep + 0.5*l
    if a < 0 or b > L:
        raise ValueError("ramp does not fit in the stack")
    T = np.where(z >= b, 0.0, np.sign(S)*q*(b - z))
    return np.where(z < a, S, T)


def mismatchStepSweep(z, S, q, zStep):
    """Same case as computed by the top-down sweep: no friction above zStep,
    ramp of length |S|/q below it."""
    T = np.where(z >= zStep, 0.0, np.sign(S)*np.minimum(abs(S), q*(zStep - z)))
    return T


def openBottom(z, S, q, L, LOpen):
    """Gap open over [0, LOpen] (stick value S there), contact and no
    mismatch above, one load step: the bottom part of the contact zone
    slides over a length b, the top stays stuck with T = 0."""
    b = -LOpen + np.sqrt(LOpen**2 + 2*LOpen*abs(S)/q)
    if b > L - LOpen:
        raise ValueError("slip zone longer than the contact zone")
    zb = LOpen + b
    T = np.where(z >= zb, 0.0, np.sign(S)*q*(zb - z))
    return np.where(z < LOpen, np.sign(S)*q*b, T), b


# ---------------------------------------------------------------------------
# Self-tests
# ---------------------------------------------------------------------------

def _bruteForce(S, w, c, U=None):
    """Small problems with a general optimiser (scipy), for checking."""
    from scipy.optimize import minimize

    n = len(S)
    cons = []
    for j in range(n):
        if j == 0:
            cons.append({"type": "ineq", "fun": lambda T, j=j: c[j] - T[0]})
            cons.append({"type": "ineq", "fun": lambda T, j=j: c[j] + T[0]})
        else:
            cons.append({"type": "ineq",
                         "fun": lambda T, j=j: c[j] - (T[j] - T[j - 1])})
            cons.append({"type": "ineq",
                         "fun": lambda T, j=j: c[j] + (T[j] - T[j - 1])})
        if U is not None:
            cons.append({"type": "ineq", "fun": lambda T, j=j: U[j] - T[j]})

    res = minimize(lambda T: 0.5*np.sum(w*(T - S)**2), np.zeros(n),
                   jac=lambda T: w*(T - S), constraints=cons, method="SLSQP",
                   options={"ftol": 1e-14, "maxiter": 1000})
    return res.x


def _kktError(T, S, w, c, tol=1e-9):
    """Largest violation of the Coulomb conditions (no upper bound)."""
    F = np.diff(np.concatenate([[0.0], T]))
    ds = slip(T, S, w)
    scale = max(np.max(np.abs(S)), 1.0)*max(np.max(w), 1e-300)

    err = max(0.0, np.max(np.abs(F) - c))/max(np.max(c), 1e-300)
    for j in range(len(T)):
        if abs(F[j]) < c[j] - tol*max(c[j], 1.0):
            err = max(err, abs(ds[j])/scale)       # stuck: no movement
        elif F[j] < 0:
            err = max(err, max(0.0, -ds[j])/scale)  # fuel must move up
        elif F[j] > 0:
            err = max(err, max(0.0, ds[j])/scale)   # fuel must move down
    return err


def selfTest():
    ok = True
    rng = np.random.default_rng(1)

    def report(name, err, tol):
        nonlocal ok
        passed = err <= tol
        ok = ok and passed
        print("%-58s %10.2e  (tol %.0e) %s"
              % (name, err, tol, "ok" if passed else "FAILED"))

    # 1. Random small problems against a general optimiser
    errB = errU = errK = 0.0
    for trial in range(200):
        n = rng.integers(3, 12)
        S = rng.normal(0, 1, n)
        w = rng.uniform(0.2, 2, n)
        cap = rng.uniform(0, 0.6, n)*(rng.uniform(0, 1, n) > 0.25)
        c = segment_capacity(cap)

        T = coulomb_exact(S, w, c)
        errB = max(errB, np.max(np.abs(T - _bruteForce(S, w, c))))
        errK = max(errK, _kktError(T, S, w, c))

        U = rng.uniform(-0.2, 1, n)
        U = np.maximum(U, 0.0)
        TU = coulomb_exact(S, w, c, U)
        errU = max(errU, np.max(np.abs(TU - _bruteForce(S, w, c, U))))

    report("random problems vs general optimiser", errB, 1e-6)
    report("random problems with no-tension bound vs optimiser", errU, 1e-6)
    report("random problems: Coulomb conditions", errK, 1e-8)

    # Continuous-rod checks on N slices
    N, L, q = 2000, 0.1, 1e5
    h = np.full(N, L/N)
    z = L - (np.arange(N) + 0.5)*h[0]       # slice centres, top first
    cap = np.full(N, q*h[0])
    C = np.full(N, 1e-8)
    S1 = -4e3                                # slip length 0.04 m

    # 2. Uniform mismatch: exact at the centres, sweep identical
    hist = History(N)
    T = hist.step(np.full(N, S1), C, cap, h)
    report("slip zone vs closed form (N = 2000)",
           np.max(np.abs(T - slipZone(z, S1, q, L)))/abs(S1), 1e-10)
    report("slip zone: sweep = exact",
           np.max(np.abs(T - sweep_offbeat(np.full(N, S1),
                                           segment_capacity(cap))))/abs(S1),
           1e-10)

    # 3. Load, unload to 0, reload, load to 2x: Masing rule
    histE = History(N)
    histS = History(N, method="sweep")
    TRef = np.zeros(N)
    SPrev = 0.0
    errM = errMS = 0.0
    for SNow in [S1, 0.0, S1, 2*S1, 0.5*S1]:
        TE = histE.step(np.full(N, SNow), C, cap, h)
        TS = histS.step(np.full(N, SNow), C, cap, h)
        TRef = masingStep(z, TRef, SNow - SPrev, q, L)
        SPrev = SNow
        errM = max(errM, np.max(np.abs(TE - TRef))/abs(S1))
        errMS = max(errMS, np.max(np.abs(TS - TE))/abs(S1))
    report("load-unload-reload vs Masing closed form", errM, 1e-10)
    report("load-unload-reload: sweep = exact", errMS, 1e-10)

    # 4. Mismatch only in the lower half: exact vs closed form, sweep differs
    SStep = np.where(z < 0.5*L, S1, 0.0)
    T = coulomb_exact(SStep, h*C, segment_capacity(cap))
    TS = sweep_offbeat(SStep, segment_capacity(cap))
    report("mismatch step vs closed form (error ~ slice height)",
           np.max(np.abs(T - mismatchStep(z, S1, q, L, 0.5*L)))/abs(S1), 2e-3)
    report("mismatch step: sweep vs its closed form",
           np.max(np.abs(TS - mismatchStepSweep(z, S1, q, 0.5*L)))/abs(S1),
           2e-3)
    dSweep = np.max(np.abs(TS - T))/abs(S1)
    print("    mismatch step: sweep differs from Coulomb by %.0f %% of |S|"
          " (closed form 50 %%)" % (100*dSweep))

    # Same case in 100 load steps: does the answer depend on the path?
    histP = History(N)
    for f in np.linspace(0.01, 1, 100):
        TP = histP.step(f*SStep, C, cap, h)
    dPath = np.max(np.abs(TP - T))/abs(S1)
    print("    mismatch step in 100 load steps vs 1 step: %.1f %% of |S|"
          % (100*dPath))

    # 5. Gap open over the lower half, contact above: stick value S2 > 0 in
    # the open part (fuel shorter than the clad)
    S2 = 1.5e3
    capOpen = np.where(z < 0.5*L, 0.0, q*h[0])
    SOpen = np.where(z < 0.5*L, S2, 0.0)
    T = coulomb_exact(SOpen, h*C, segment_capacity(capOpen))
    TRef, b = openBottom(z, S2, q, L, 0.5*L)
    report("open bottom vs closed form (error ~ slice height)",
           np.max(np.abs(T - TRef))/S2, 2e-3)
    TS = sweep_offbeat(SOpen, segment_capacity(capOpen))
    print("    open bottom: Coulomb slip length %.1f mm, max T %.0f N; "
          "sweep max T %.1f N" % (1e3*b, np.max(T), np.max(TS)))

    print("Self-test %s" % ("passed" if ok else "FAILED"))
    return ok


if __name__ == "__main__":
    import sys
    sys.exit(0 if selfTest() else 1)
