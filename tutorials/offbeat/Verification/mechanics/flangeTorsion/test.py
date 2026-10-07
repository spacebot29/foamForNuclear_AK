#!/usr/bin/env python3
"""
Flange BC verification: a pipe held by `flange` at z = 0, twisted by a torque T
at the free end and heated uniformly by dT. Torsion and free thermal expansion
superpose exactly: u_r = alpha*dT*r, u_theta = T*r*z/(G*J), u_z = alpha*dT*z,
sigma_thetaz = T*r/J and all other stresses zero.
"""
import glob
import sys

import numpy as np

E, nu, alpha, dT = 200e9, 0.3, 1e-5, 100.0
ri, ro, L, T = 0.04, 0.05, 0.2, 2000.0
G = E/(2*(1 + nu))
J = np.pi/2*(ro**4 - ri**4)
tol = 0.005

u_scale = max(alpha*dT*ro, T*ro*L/(G*J))
s_scale = T*ro/J


def load(name):
    f = sorted(glob.glob(f"postProcessing/xyGraph_ESI/*/{name}_D_sigmaCyl.xy"))[-1]
    x, y, z, Dx, Dy, Dz, s_rr, s_rt, s_rz, s_tt, s_tz, s_zz = np.loadtxt(f, ndmin=2).T
    r = np.hypot(x, y)
    th = np.arctan2(y, x)
    return dict(
        r=r, z=z, uz=Dz,
        ur=Dx*np.cos(th) + Dy*np.sin(th),
        ut=-Dx*np.sin(th) + Dy*np.cos(th),
        s_tz=s_tz, s_other=np.abs(np.vstack([s_rr, s_tt, s_zz, s_rt, s_rz])).max(axis=0),
    )


def errors(p):
    return {
        "u_r": np.abs(p["ur"] - alpha*dT*p["r"]).max()/u_scale,
        "u_theta": np.abs(p["ut"] - T*p["r"]*p["z"]/(G*J)).max()/u_scale,
        "u_z": np.abs(p["uz"] - alpha*dT*p["z"]).max()/u_scale,
        "sigma_thetaz": np.abs(p["s_tz"] - T*p["r"]/J).max()/s_scale,
        "other stresses": p["s_other"].max()/s_scale,
    }


radial = load("radialProfile")
axial = load("axialProfile")

print("Axial line, r = %.3f cm" % (axial["r"][0]*100))
print()
print("| z (cm) | u_r (um) | u_r exact (um) | u_theta (um) | u_theta exact (um) |")
print("|:-:|:-:|:-:|:-:|:-:|")
for i in range(len(axial["z"])):
    r, z = axial["r"][i], axial["z"][i]
    print(f"| {z*100:.1f} | {axial['ur'][i]*1e6:.3f} | {alpha*dT*r*1e6:.3f} "
          f"| {axial['ut'][i]*1e6:.3f} | {T*r*z/(G*J)*1e6:.3f} |")
print()
print("| Line | Quantity | Max error / scale | Status |")
print("|:--|:--|:-:|:-:|")
failed = False
for line, p in (("radial", radial), ("axial", axial)):
    for name, err in errors(p).items():
        ok = err < tol
        failed |= not ok
        print(f"| {line} | {name} | {err:.2e} | {'Passed' if ok else 'Failed'} |")

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    r = axial["r"][0]
    zz = np.linspace(0, axial["z"].max() + 0.01, 50)
    plt.plot(zz*100, T*r*zz/(G*J)*1e6, "C0", label="u_theta, analytical")
    plt.plot(axial["z"]*100, axial["ut"]*1e6, "C0o", label="u_theta, OFFBEAT")
    plt.plot(zz*100, alpha*dT*r*np.ones_like(zz)*1e6, "C1", label="u_r, analytical")
    plt.plot(axial["z"]*100, axial["ur"]*1e6, "C1s", label="u_r, OFFBEAT")
    plt.xlabel("z (cm)")
    plt.ylabel("Displacement (um)")
    plt.legend()
    plt.savefig("flangeTorsion.png", dpi=150, bbox_inches="tight")
except ImportError:
    pass

sys.exit(1 if failed else 0)
