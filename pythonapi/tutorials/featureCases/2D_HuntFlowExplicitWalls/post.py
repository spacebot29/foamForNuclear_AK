# post.py: the MHD pressure-drop coefficient K against the reference value,
# and the potential across the duct and the walls (figures/)
import os

import matplotlib.pyplot as plt

from case import build_case, pressure_drop_coefficient, A, TW, K_REF

FIGDIR = "figures"
TOLERANCE = 0.015   # as tutorials/featureCases/2D_HuntFlowExplicitWalls/Alltest (see its README.md)


if __name__ == "__main__":
    os.makedirs(FIGDIR, exist_ok=True)
    case, fluid, wall = build_case()

    # --- K from the pressure-gradient source of meanVelocityForce
    G, K = pressure_drop_coefficient(case.caseFolder)
    error = K / K_REF - 1
    print(f"Pressure gradient G = {G:g} Pa/m")
    print(f"K = G a^2/(mu u0) = {K:.1f}, reference {K_REF}: {100 * error:+.2f} %")
    print("Within tolerance" if abs(error) <= TOLERANCE else "Out of tolerance",
          f"({100 * TOLERANCE:g} %)")

    # --- Electric potential along x = a/2, across the fluid and both walls,
    # at the end time
    endTime = case.settings.endTime
    xs, zc = A / 2, 0.005
    plt.figure(figsize=(8, 4))
    for region, (y1, y2) in [
        (fluid.region, (-A, A)),
        (wall.region, (A, A + TW)),
        (wall.region, (-A - TW, -A)),
    ]:
        points, Pot = case.sample_over_line(region, endTime, "Pot", (xs, y1, zc), (xs, y2, zc))
        plt.plot(points[:, 1] / A, Pot, label=region if y1 < A else None)
    plt.xlabel("y / a")
    plt.ylabel("Pot [V]")
    plt.title(f"Potential at x = a/2, t = {endTime} s")
    plt.grid(True)
    plt.legend()
    plt.tight_layout()
    plt.savefig(os.path.join(FIGDIR, "fig_results_potential.png"))
    plt.close()
