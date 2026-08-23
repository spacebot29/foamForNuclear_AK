#!/usr/bin/env python3

from pathlib import Path
import csv
import numpy as np

HERE = Path(__file__).resolve().parent

EXP_FILE = HERE / "experimentalProfiles_digitized.csv"
CASE = HERE.parent

sampled = sorted(
    CASE.glob(
        "postProcessing/LiuBankoffLD36/fluidRegion/*/"
        "LD36_theta45_alpha.vapour_U.liquid_U.vapour.csv"
    )
)

CFD_FILE = (
    sampled[-1]
    if sampled
    else HERE / "referenceCFDProfile_t4_LD36.csv"
)


def read_experiment():
    data = {}
    with EXP_FILE.open(newline="") as f:
        for row in csv.DictReader(f):
            q = row["quantity"]
            data.setdefault(q, []).append(
                (
                    float(row["r_over_R"]),
                    float(row["value"]),
                    float(row["estimated_digitization_uncertainty"]),
                )
            )
    return data


def read_cfd():
    with CFD_FILE.open(newline="") as f:
        rows = list(csv.DictReader(f))

    # Bundled normalized reference profile
    if "r_over_R" in rows[0]:
        r = np.array([float(x["r_over_R"]) for x in rows])

        return r, {
            "gas_velocity":
                np.array([float(x["U_vapour_axial_m_s"]) for x in rows]),
            "liquid_velocity":
                np.array([float(x["U_liquid_axial_m_s"]) for x in rows]),
            "void_fraction":
                np.array([float(x["alpha_vapour"]) for x in rows]),
        }

    # Raw OpenFOAM sampling output
    distance = np.array([float(x["distance"]) for x in rows])
    r = distance / distance[-1]

    return r, {
        "gas_velocity":
            np.array([float(x["U.vapour_2"]) for x in rows]),
        "liquid_velocity":
            np.array([float(x["U.liquid_2"]) for x in rows]),
        "void_fraction":
            np.array([float(x["alpha.vapour"]) for x in rows]),
    }


exp = read_experiment()
r_cfd, cfd = read_cfd()

print("Liu-Bankoff Set 1 — L/D = 36")
print()
print(
    f"{'quantity':<18}"
    f"{'bias':>12}"
    f"{'MAE':>12}"
    f"{'RMSE':>12}"
    f"{'max|err|':>12}"
)

for q, points in exp.items():
    if q not in cfd:
        continue

    points = sorted(points)
    r_exp = np.array([p[0] for p in points])
    y_exp = np.array([p[1] for p in points])

    y_cfd = np.interp(r_exp, r_cfd, cfd[q])
    err = y_cfd - y_exp

    print(
        f"{q:<18}"
        f"{np.mean(err):12.6g}"
        f"{np.mean(np.abs(err)):12.6g}"
        f"{np.sqrt(np.mean(err**2)):12.6g}"
        f"{np.max(np.abs(err)):12.6g}"
    )

try:
    import matplotlib.pyplot as plt
except ImportError:
    raise SystemExit(0)

labels = {
    "gas_velocity": ("Gas axial velocity", "m/s"),
    "liquid_velocity": ("Liquid axial velocity", "m/s"),
    "void_fraction": ("Gas volume fraction", "-"),
}

for q, points in exp.items():
    if q not in cfd:
        continue

    points = sorted(points)
    r_exp = np.array([p[0] for p in points])
    y_exp = np.array([p[1] for p in points])

    fig, ax = plt.subplots()
    ax.plot(r_cfd, cfd[q], label="Simulation")
    ax.scatter(r_exp, y_exp, label="Experiment")

    ax.set_xlabel("r/R")
    ax.set_ylabel(f"{labels[q][0]} [{labels[q][1]}]")
    ax.set_xlim(0, 1)
    ax.grid(True)
    ax.legend()

    fig.tight_layout()
    fig.savefig(HERE / f"{q}.png", dpi=200)
    plt.close(fig)
