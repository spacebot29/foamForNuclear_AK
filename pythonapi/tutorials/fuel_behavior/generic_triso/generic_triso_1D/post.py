"""
Post-processing of the full TRISO particle:

1. result figure (results.png): gas pressure and moles, gap width with the
   buffer outer surface temperature, and SiC/IPyC failure probability against
   irradiation time;
2. hand check at the end of the run (t = 5e7 s, power off, uniform 1298 K):
   fission count, CO (Proksch, GA or none, as set in the case), fission gas,
   initial He, gap and buffer gas volumes (buffer pores from the buffer mass),
   pressure (ideal gas or Redlich-Kwong), radial stress on the loaded
   surfaces, and at the last written time under power the gap temperature
   drop (and the GA CO from the kernel surface temperature); fission products:
   Kr production, mass balance and concentration continuity across the gap;
   Weibull failure probability of the SiC and IPyC from the end stresses.
   Prints the errors and 'Test passed'/'Test failed' (exit 1).

Usage
-----
    python post.py [caseFolder]
"""
import glob
import math
import os
import re
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

case = sys.argv[1] if len(sys.argv) > 1 else "case"
day = 86400.0
W = dict(Ar=39.948, He=4.0026, Kr=83.8, Ne=20.183, Rn=222, Xe=131.3, CO=28.01)
species = ["Ar", "He", "Kr", "Ne", "Rn", "Xe", "CO"]

# Gas state at the last outer iteration of each time step
t, p, n = [], [], []
state = {}
for line in open(f"{case}/log.offbeat"):
    m = re.match(r"^Time = ([-0-9.eE+]+)", line)
    if m:
        if "t" in state and "p" in state:
            t.append(state["t"]); p.append(state["p"]); n.append(state["n"])
        state = {"t": float(m.group(1))}
        continue
    m = re.match(r"\tGas pressure: ([-0-9.eE+]+)", line)
    if m:
        state["p"] = float(m.group(1))
    m = re.match(r"\tGas mass: ([-0-9.eE+]+)", line)
    if m:
        state["m"] = float(m.group(1))
    m = re.match(r"\tY: 7\((.*)\)", line)
    if m and "m" in state:
        Y = [float(x) for x in m.group(1).split()]
        state["n"] = [Y[i]*state["m"]/(W[s]/1e3) for i, s in enumerate(species)]
if "t" in state and "p" in state:
    t.append(state["t"]); p.append(state["p"]); n.append(state["n"])
t, p, n = np.array(t)/day, np.array(p)/1e6, np.array(n)

def probe(field):
    d = np.loadtxt(f"{case}/postProcessing/gapProbes/0/{field}")
    return d[:, 0]/day, d[:, 1]

fig, ax = plt.subplots(1, 3, figsize=(16, 4))

ax[0].plot(t, p, "k-", label="pressure")
ax[0].set_xlabel("time (days)")
ax[0].set_ylabel("gas pressure (MPa)")
axn = ax[0].twinx()
for s, style in [("Xe", "b--"), ("Kr", "c--"), ("CO", "r--"), ("He", "g--")]:
    axn.plot(t, n[:, species.index(s)], style, label=s)
axn.set_ylabel("moles in the wedge")
h0, l0 = ax[0].get_legend_handles_labels()
h1, l1 = axn.get_legend_handles_labels()
ax[0].legend(h0 + h1, l0 + l1, loc="upper left")

tg, gap = probe("gapWidth")
ax[1].plot(tg, gap/1e-6, "k-", label="gap width")
ax[1].set_xlabel("time (days)")
ax[1].set_ylabel("buffer-IPyC gap width (um)")
axT = ax[1].twinx()
tT, T = probe("T")
axT.plot(tT, T, "r--", label="T buffer outer surface")
axT.set_ylabel("temperature (K)")
h0, l0 = ax[1].get_legend_handles_labels()
h1, l1 = axT.get_legend_handles_labels()
ax[1].legend(h0 + h1, l0 + l1, loc="lower right")

weibull = glob.glob(f"{case}/postProcessing/weibullFailure/*/weibullFailure.dat")[0]
with open(weibull) as f:
    wHeader = f.readline().lstrip("#").split()
wData = np.loadtxt(weibull, comments="#", ndmin=2)
w = {k: wData[:, i] for i, k in enumerate(wHeader)}
for layer, style in [("SiC", "k-"), ("IPyC", "b-")]:
    ax[2].semilogy(w["Time"]/day, np.maximum(w[f"PfMax_{layer}"], 1e-12), style,
                   label=f"{layer} (largest so far)")
    ax[2].semilogy(w["Time"]/day, np.maximum(w[f"Pf_{layer}"], 1e-12),
                   style[0] + ":", label=f"{layer} (current stress)")
ax[2].set_ylim(1e-8, 1)
ax[2].set_xlabel("time (days)")
ax[2].set_ylabel("Weibull failure probability")
ax[2].legend(loc="center right", fontsize=8)

fig.tight_layout()
fig.savefig("results.png", dpi=150)
print("results.png written")


# Hand check
# Case inputs (see case.py)
um = 1e-6
r_kernel, r_buffer = 251*um, 346*um
rho_buffer, rhoTD_buffer = 1050.0, 2250.0
p0, T0, p_outer = 0.1e6, 1298.0, 0.1e6
q, Ef = 3e9, 3.2e-11                      # W/m3, J/fission
vhgr_t = [0.0, 3600.0, 4.99964e7, 5e7]
vhgr_q = [0.0, q, q, 0.0]
wedge = 0.25*math.pi/180

R, NA, sigma = 8.314462618, 6.02214076e23, 5.670374e-8
W = dict(Ar=39.948, He=4.0026, Kr=83.8, Ne=20.183, Rn=222, Xe=131.3, CO=28.01)

# Gas options of the case (constant/solverDict)
solverDict = open(f"{case}/constant/solverDict").read()


def option(key, default):
    m = re.search(r"\n\s*" + key + r"\s+([^;\s]+);", solverDict)
    return m.group(1) if m else default


CO_model = option("COProductionModel", "Proksch")
EOS = option("equationOfState", "idealGas")
porosity = option("bufferPorosity", None)
porosity = float(porosity) if porosity else None
fU = float(option("fissionFractionU", 1.0))
fPu = float(option("fissionFractionPu", 0.0))
recoil = float(option("recoilRange", 0.0))
print(f"Case: CO {CO_model}, equation of state {EOS}, buffer porosity "
      + (f"{porosity:g} (constant)" if porosity else "from the buffer mass")
      + f", recoil range {recoil:g} m")

# Redlich-Kwong, critical constants (K, Pa) as in gapTRISO (CRC Handbook)
Tc = dict(Xe=289.73, Ne=44.4, Ar=150.87, Kr=209.46, Rn=377.0, He=5.19, CO=132.86)
Pc = dict(Xe=5.84e6, Ne=2.76e6, Ar=4.898e6, Kr=5.50e6, Rn=6.28e6, He=0.227e6,
          CO=3.494e6)


def Z_RK(x, p, T):
    """Largest real root of the RK cubic (numpy.roots), 1 for ideal gas."""
    if EOS != "RedlichKwong":
        return 1.0
    a = sum(x[s]*math.sqrt(0.42748*R**2*Tc[s]**2.5/Pc[s]) for s in x)**2
    b = sum(x[s]*0.08664*R*Tc[s]/Pc[s] for s in x)
    A, B = a*p/(R**2*T**2.5), b*p/(R*T)
    roots = np.roots([1, -1, A - B - B**2, -A*B])
    return max(r.real for r in roots if abs(r.imag) < 1e-12)


def moles(x, p, volumes):
    return sum(p*V/(Z_RK(x, p, T)*R*T) for V, T in volumes if V > 0)


def p_of_moles(x, n, volumes):
    """Bisection on p: moles(p) increases with p."""
    lo, hi = 0.0, 10*n*R/sum(V/T for V, T in volumes if V > 0)
    for _ in range(200):
        mid = 0.5*(lo + hi)
        lo, hi = (mid, hi) if moles(x, mid, volumes) < n else (lo, mid)
    return 0.5*(lo + hi)

# Model fraction of the whole particle: solid angle/4pi of the 1D wedge
fraction = 4*math.asin(math.sin(wedge/2)**2)/(4*math.pi)
sphere = lambda r: 4/3*math.pi*r**3

tests = []


def check(name, value, reference, tol=None):
    """Compare with the hand value; tol None: printed only, not tested."""
    err = abs(value/reference - 1)
    if tol is not None:
        tests.append(err <= tol)
    print(f"{name:42s} OFFBEAT {value:12.5e}  hand {reference:12.5e}"
          f"  error {100*err:6.3f} %  "
          + (f"(tolerance {100*tol:g} %)" if tol is not None else "(not tested)"))


def times():
    return sorted(
        (d for d in os.listdir(case) if re.fullmatch(r"[0-9.e+]+", d)),
        key=float)


def patch_value(time, field, patch):
    text = open(f"{case}/{time}/{field}").read()
    block = re.search(r"\n    " + patch + r"\n    \{(.*?)\n    \}", text, re.S)
    value = re.search(r"\n\s+value\s+uniform \(?([-0-9.eE+]+)", block.group(1))
    return float(value.group(1))


def entry(text, key):
    return float(re.search(key + r"\s+([-0-9.eE+]+);", text).group(1))


def gap_state(time):
    """Last 'Gap conditions' block of the time step: molar fractions,
    atoms released by SCIANTIX, moles of CO and atoms produced."""
    log = open(f"{case}/log.offbeat").read()
    start = log.index(f"\nTime = {float(time):.8g} ")
    end = log.find("\nTime = ", start + 1)
    step = log[start:end if end > 0 else len(log)]
    M = re.findall(r"\tM: 7\((.*)\)", step)[-1].split()
    Y = re.findall(r"\tY: 7\((.*)\)", step)[-1].split()
    mass = float(re.findall(r"\tGas mass: ([-0-9.eE+]+)", step)[-1])
    nCO = float(Y[species.index("CO")])*mass/(W["CO"]/1e3)
    released = re.findall(r"atoms released ([-0-9.eE+]+)", step)
    produced = re.findall(r"atoms produced ([-0-9.eE+]+)", step)
    return ([float(x) for x in M], float(released[-1]) if released else None,
            nCO, float(produced[-1]) if produced else None)


def kernel_surface_T(time):
    """Temperature at the kernel radius from the radial profile."""
    csv = glob.glob(f"{case}/postProcessing/radialProfile/{time}/*.csv")[0]
    profile = np.genfromtxt(csv, delimiter=",", names=True)
    return np.interp(r_kernel, profile["x"], profile["T"])


def fissions_until(time):
    tt = np.linspace(0, float(time), 200001)
    return np.trapezoid(np.interp(tt, vhgr_t, vhgr_q), tt)*Vkernel/Ef


tEnd = times()[-1]
gapGas = open(f"{case}/{tEnd}/uniform/gapGas").read()

# Fission count in the wedge
Vkernel = sphere(r_kernel)*fraction
fissions = fissions_until(tEnd)
check("fissions (wedge)", entry(gapGas, "totalFission"), fissions, 1e-3)

# Gas inventory (wedge), mol
Y = {k: entry(gapGas, k) for k in W}
mass = entry(gapGas, "gasMass")
n = {k: Y[k]*mass/(W[k]/1e3) for k in W}

def GA(T):
    return min(0.625, 1.64*math.exp(-3311/T))


if CO_model == "Proksch":
    Tavg = entry(gapGas, "integratedTemperature")/float(tEnd)
    OF = min(0.40*fU + 0.85*fPu, float(tEnd)**2/(1.211e10*10**(8500/Tavg)))
    check("CO, Proksch O/F (mol)", n["CO"], fissions*OF/NA, 1e-3)
elif CO_model == "GA":
    check("CO, GA (mol)", n["CO"], fissions*GA(kernel_surface_T(tEnd))/NA, 1e-3)
else:
    tests.append(n["CO"] == 0)
    print(f"{'CO, none (mol)':42s} OFFBEAT {n['CO']:12.5e}  expected 0")

# Recoil: fraction F of the produced gas goes to the buffer, the rest
# follows the SCIANTIX release (sphere, x = range/radius)
_, released, _, produced = gap_state(tEnd)
x = min(recoil/r_kernel, 2.0)
F = 0.75*x - x**3/16
check("Xe + Kr = (1-F) release + F produced (mol)", n["Xe"] + n["Kr"],
      ((1 - F)*released + F*produced)/NA, 2e-3)
print(f"{'':42s} recoil fraction F {F:.4f}, SCIANTIX release fraction "
      f"{released/produced:.4f}")

# Buffer pores as fabricated: constant porosity or 1 - rho/rhoTD
porosity0 = porosity if porosity else 1 - rho_buffer/rhoTD_buffer
Vbuffer0 = porosity0*(sphere(r_buffer) - sphere(r_kernel))*fraction
check("initial He (mol)", n["He"],
      moles(dict(He=1.0), p0, [(Vbuffer0, T0)]), 1e-3)

# Current volumes from the surface displacements (whole particle)
uBuf = patch_value(tEnd, "D", "bufferOuter")
uIPyC = patch_value(tEnd, "D", "ipycInner")
csv = glob.glob(f"{case}/postProcessing/radialProfile/{tEnd}/*.csv")[0]
profile = np.genfromtxt(csv, delimiter=",", names=True)
uKer = np.interp(r_kernel, profile["x"], profile["D_0"])

Vgap = sphere(r_buffer + uIPyC) - sphere(r_buffer + uBuf)
Vshell = sphere(r_buffer + uBuf) - sphere(r_kernel + uKer)
if porosity:
    Vbuf = porosity*Vshell
else:
    # Solid volume = buffer mass/theoretical density (no mass change)
    Vbuf = Vshell - rho_buffer/rhoTD_buffer*(sphere(r_buffer) - sphere(r_kernel))
VgapCode = entry(gapGas, r"gapVolume \(in the corresponding whole sphere\)")
VbufCode = entry(gapGas, r"BufferGasVolume \(in the corresponding whole sphere\)")
check("free volume gap + buffer, whole part. (m3)",
      VgapCode + VbufCode, Vgap + Vbuf, 5e-3)
# The split between gap and buffer pores depends on the buffer outer surface,
# whose mesh points get a displacement interpolated from the face and cell
# values (discretisation error, decreases with the cell size)
check("  gap volume (m3)", VgapCode, Vgap)
check("  buffer gas volume (m3)", VbufCode, Vbuf)

# Pressure with the code volumes and temperatures
volumes = [
    (entry(gapGas, r"gapVolume \(in the OFFBEAT model\)"), entry(gapGas, "gapTemperature")),
    (entry(gapGas, r"BufferGasVolume \(in the OFFBEAT model\)"),
     entry(gapGas, "BufferGasTemperature")),
]
nTot = sum(n.values())
x = {s: n[s]/nTot for s in n}
p = entry(gapGas, "gasPressure")
p_ideal = nTot*R/sum(V/T for V, T in volumes)
check(f"pressure, {EOS} (Pa)", p, p_of_moles(x, nTot, volumes), 1e-4)
print(f"{'':42s} ideal gas {p_ideal:10.4e} Pa, ratio {p/p_ideal:.4f}")

# Radial stress on the loaded surfaces equals minus the applied pressure
for patch, load in [("ipycInner", p), ("outer", p_outer)]:
    check(f"sigma_rr on {patch} (Pa)", -patch_value(tEnd, "sigma", patch), load, 1e-3)

# No gas load on the buffer outer surface (open gap, gas in the pores)
sBuf = patch_value(tEnd, "sigma", "bufferOuter")
tests.append(abs(sBuf) <= 1e-3*p)
print(f"{'sigma_rr on bufferOuter (Pa)':42s} OFFBEAT {-sBuf:12.5e}  "
      f"|sigma_rr|/p {abs(sBuf)/p:.2e}  (tolerance 1e-03)")

# Gap temperature drop under power vs concentric spheres, current radii
tHot = [t for t in times() if 0 < float(t) < vhgr_t[2]][-1]
T1 = patch_value(tHot, "T", "bufferOuter")
T2 = patch_value(tHot, "T", "ipycInner")
rIn = r_buffer + patch_value(tHot, "D", "bufferOuter")
rOut = r_buffer + patch_value(tHot, "D", "ipycInner")

M, _, nCOhot, _ = gap_state(tHot)
A = dict(Ar=4.092e-4, He=2.531e-3, Kr=1.966e-4, Ne=5.0e-5, Rn=1.0, Xe=9.825e-5, CO=1.403e-4)
B = dict(Ar=0.6748, He=0.7146, Kr=0.7006, Ne=0.9228, Rn=1.0, Xe=0.7334, CO=0.9090)
Tm = 0.5*(T1 + T2)
ks = {s: A[s]*Tm**B[s] for s in species}
kGas = 0.0
for i, si in enumerate(species):
    if M[i] <= 0:
        continue
    s = 0.0
    for j, sj in enumerate(species):
        if i == j:
            continue
        Mi, Mj = W[si], W[sj]
        phi = (1 + (ks[si]/ks[sj])**0.5*(Mi/Mj)**0.25)**2/(2**1.5*(1 + Mi/Mj)**0.5)
        s += phi*(1 + 2.41*(Mi - Mj)*(Mi - 0.142*Mj)/(Mi + Mj)**2)*M[j]
    kGas += ks[si]*M[i]/(M[i] + s)

roughness = 2e-6
Q = q*sphere(r_kernel)
G = (4*math.pi*kGas/((1/rIn - 1/rOut) + roughness/rIn**2)
     + sigma*(T1 + T2)*(T1**2 + T2**2)*4*math.pi*rIn**2)
check(f"gap temperature drop at {float(tHot):.3g} s (K)", T1 - T2, Q/G, 2e-2)

# GA under power: CO from the current kernel surface temperature
if CO_model == "GA":
    Tk = kernel_surface_T(tHot)
    check(f"CO, GA at {float(tHot):.3g} s, T_k = {Tk:.1f} K (mol)", nCOhot,
          fissions_until(tHot)*GA(Tk)/NA, 5e-3)

# Fission products (Cs, Ag, Kr): last 'Fission products transport' block
log = open(f"{case}/log.offbeat").read()
block = log[log.rindex("Fission products transport:"):]
fp = {}
for s in ["Cs", "Ag", "Kr"]:
    get = lambda key: float(re.search(key + r" " + s + r" amount: ([-0-9.eE+]+)",
                                      block).group(1))
    fp[s] = dict(produced=float(re.search(r"Production of " + s + r": ([-0-9.eE+]+)",
                                          block).group(1)),
                 released=get("Released"), remained=get("Remained"),
                 decayed=get("Decayed"))
check("Kr produced, yield 0.297 (mol)", fp["Kr"]["produced"], fissions*0.297/NA, 1e-3)
for s, v in fp.items():
    balance = v["remained"] + v["released"] + v["decayed"]
    check(f"{s} in particle + released + decayed (mol)", balance, v["produced"], 1e-5)
    print(f"{'':42s} release fraction {v['released']/v['produced']:.4e}")

# No transfer resistance: same concentration on both sides of the gap
for s in fp:
    check(f"N_{s} on ipycInner vs bufferOuter (mol/m3)",
          patch_value(tEnd, f"N_{s}", "ipycInner"),
          patch_value(tEnd, f"N_{s}", "bufferOuter"), 1e-6)

# Weibull failure probability at the end from the cell stresses (case.py
# parameters): SiC volume integral of the tensile principal stresses over
# the whole particle, IPyC median strength on the maximum principal stress
zoneText = open(f"{case}/constant/polyMesh/cellZones").read()
zones = {m.group(1): [int(c) for c in m.group(2).split()] for m in re.finditer(
    r"(\w+)\s*\{[^}]*?cellLabels\s+List<label>\s*\d+\s*\(([^)]*)\)", zoneText, re.S)}
sigmaText = open(f"{case}/{tEnd}/sigma").read()
block = re.search(r"internalField\s+nonuniform\s+List<symmTensor>\s*\d+\s*\((.*?)\n\)\s*;",
                  sigmaText, re.S).group(1)
S = np.array([[float(c) for c in row.split()] for row in re.findall(r"\(([^()]*)\)", block)])


def principal(cells):
    xx, xy, xz, yy, yz, zz = S[cells].T
    return np.linalg.eigvalsh(np.array([[xx, xy, xz], [xy, yy, yz], [xz, yz, zz]]).transpose(2, 0, 1))


# SiC cells: uniform radial cells between 387 and 422 um, in zone order
m, s0 = 6.0, 9.64e6
edges = np.linspace(387*um, 422*um, len(zones["SiC"]) + 1)
Vcells = sphere(edges[1:]) - sphere(edges[:-1])
risk = np.sum(np.sum((np.maximum(principal(zones["SiC"]), 0)/s0)**m, axis=1)*Vcells)
check("SiC failure probability (volume)", w["Pf_SiC"][-1], -math.expm1(-risk), 1e-3)

m, sm = 5.0, 200e6
sMax = max(principal(zones["IPyC"]).max(), 0)
check("IPyC failure probability (max stress)", w["Pf_IPyC"][-1],
      -math.expm1(-math.log(2)*(sMax/sm)**m), 1e-3)
tests.append(np.all(np.diff(w["PfMax_SiC"]) >= 0)
             and np.all(w["PfMax_IPyC"] >= w["Pf_IPyC"]))
print(f"{'':42s} largest so far: SiC {w['PfMax_SiC'][-1]:.3e}, IPyC "
      f"{w['PfMax_IPyC'][-1]:.3e} at {w['Time'][np.argmax(w['PfMax_IPyC'] >= w['PfMax_IPyC'][-1])]/day:.0f} days")

if all(tests):
    print("Test passed")
else:
    print("Test failed")
    sys.exit(1)
