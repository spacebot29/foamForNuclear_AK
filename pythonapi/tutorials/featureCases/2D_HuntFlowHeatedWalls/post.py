# post.py: the checks of the Alltest of the tutorial (wall temperatures and
# heat flux against the analytical solution, energy balance, K against the
# frozen-conductivity reference and against the uniform wall), and the
# temperature across the duct and the walls (figures/)
import os

import matplotlib.pyplot as plt
import numpy as np

from case import (
    build_case, pressure_drop_coefficient, analytical_temperatures,
    A, TW, KAPPA, K_W, Q3, T0,
)

FIGDIR = "figures"

# Reference values and tolerances of tutorials/featureCases/2D_HuntFlowHeatedWalls/Alltest
# (see its README.md)
K_FROZEN = 1904.566     # two-region reference with the same, frozen, sigma_w (40 s)
K_UNIFORM = 2010.816    # 2D_HuntFlowExplicitWalls (uniform wall at 600 K), 40 s
DK_REF = -5.293         # K/K_UNIFORM - 1 [%], thin-wall series solution
TOL_T = 1e-2            # temperatures [K]
TOL_Q = 1e-4            # heat flux and energy balance, relative
TOL_K_FROZEN = 2e-4     # relative
TOL_DK = 0.1            # [%], absolute


def last_value(case, name: str) -> float:
    """
    Last value written by the function object `name` of the thermal wall. The
    pre-processing (GeN-Foam -initializeMappedFields) can leave a file with
    only a header, and the run then writes to <name>_0.dat: the last file
    with data is read.
    """
    folder = os.path.join(case.caseFolder, "postProcessing", "wallTM", name, "0")
    value = None
    for data in sorted(f for f in os.listdir(folder) if f.endswith(".dat")):
        with open(os.path.join(folder, data)) as f:
            lines = [line for line in f if line.strip() and not line.startswith("#")]
        if lines:
            value = float(lines[-1].split()[1])
    if value is None:
        raise RuntimeError(f"no value in the output of {name} ({folder})")
    return value


def area(case, name: str) -> float:
    """Area of the patch of a surfaceFieldValue function object [m2]."""
    folder = os.path.join(case.caseFolder, "postProcessing", "wallTM", name, "0")
    for data in sorted(f for f in os.listdir(folder) if f.endswith(".dat")):
        with open(os.path.join(folder, data)) as f:
            for line in f:
                if line.startswith("# Area"):
                    return float(line.split()[-1])
    raise RuntimeError(f"no area in the output of {name}")


def report(name: str, value: float, expected: float, deviation: float, tolerance: float) -> bool:
    ok = abs(deviation) <= tolerance
    print(f"{name:38s} {value:16.6f} {expected:16.6f} {deviation:+11.2e} {tolerance:9.1e}  "
          + ("ok" if ok else "FAILED"))
    return ok


def checks(case) -> bool:
    """The checks of the tutorial's Alltest: print them, return True if all pass."""
    ana = analytical_temperatures()
    G, K = pressure_drop_coefficient(case.caseFolder)
    Tp = last_value(case, "TheatedOuter")
    Tih = last_value(case, "TheatedInterface")
    Tic = last_value(case, "TcooledInterface")
    q = last_value(case, "qCooledOuter")
    P_in = last_value(case, "powerHeatSource")
    P_out = q * area(case, "qCooledOuter")
    dK = 100 * (K / K_UNIFORM - 1)

    print(f"{'Quantity':38s} {'Simulated':>16s} {'Expected':>16s} {'Deviation':>11s} {'Tolerance':>9s}")
    ok = [
        report("1. Peak T, heated wall [K]", Tp, ana["T_peak"], Tp - ana["T_peak"], TOL_T),
        report("1. T, heated wall/fluid [K]", Tih, ana["T_heated_interface"],
               Tih - ana["T_heated_interface"], TOL_T),
        report("1. T, fluid/cooled wall [K]", Tic, ana["T_cooled_interface"],
               Tic - ana["T_cooled_interface"], TOL_T),
        report("1. Heat flux, cooled face [W/m2]", q, ana["q"], q / ana["q"] - 1, TOL_Q),
        report("2. Power out, cooled face [W]", P_out, P_in, P_out / P_in - 1, TOL_Q),
        report("3. K", K, K_FROZEN, K / K_FROZEN - 1, TOL_K_FROZEN),
        report("4. K/K(uniform wall) - 1 [%]", dK, DK_REF, dK - DK_REF, TOL_DK),
    ]
    print(f"\nPressure gradient G = {G:g} Pa/m, K = G a^2/(mu u0) = {K:.2f}")
    print("All results within tolerance" if all(ok) else
          f"Divergent results: {ok.count(False)} test(s) out of tolerance")
    return all(ok)


if __name__ == "__main__":
    os.makedirs(FIGDIR, exist_ok=True)
    case, fluid, wallTM, wallE = build_case()

    # --- The checks of the Alltest
    checks(case)

    # --- Temperature along x = a/2, across the cooled wall, the fluid and
    # the heated wall, at the end time, with the analytical solution
    endTime = case.settings.endTime
    xs, zc = A / 2, 0.005
    k0, k1 = K_W
    q2 = Q3 * TW
    ana = analytical_temperatures()

    def Tinv(F):
        return (-k0 + np.sqrt(k0 * k0 + 2 * k1 * F)) / k1

    def Phi(T):
        return k0 * T + 0.5 * k1 * T * T

    y = np.linspace(-A - TW, A + TW, 2001)
    T_ana = np.empty_like(y)
    cooled, heated = y < -A, y > A
    fluid_ = ~(cooled | heated)
    T_ana[cooled] = Tinv(Phi(T0) + q2 * (y[cooled] + A + TW))
    T_ana[fluid_] = ana["T_cooled_interface"] + q2 * (y[fluid_] + A) / KAPPA
    s = y[heated] - A
    T_ana[heated] = Tinv(Phi(ana["T_heated_interface"]) + Q3 * (TW * s - s * s / 2))

    plt.figure(figsize=(8, 4.5))
    for region, (y1, y2), label, color in [
        (fluid.region, (-A, A), "fluidRegion (cell values)", "C0"),
        (wallTM.region, (A, A + TW), "wallTM (cell values)", "C3"),
        (wallTM.region, (-A - TW, -A), None, "C3"),
    ]:
        points, T = case.sample_over_line(region, endTime, "T", (xs, y1, zc), (xs, y2, zc))
        plt.plot(points[:, 1] / A, T, "-", color=color, lw=2.5, label=label)
    plt.plot(y / A, T_ana, "k--", lw=1, label="analytical")
    plt.xlabel("y / a")
    plt.ylabel("T [K]")
    plt.title(f"Temperature at x = a/2, t = {endTime} s")
    plt.grid(True)
    plt.legend()
    plt.tight_layout()
    plt.savefig(os.path.join(FIGDIR, "fig_results_temperature.png"))
    plt.close()
