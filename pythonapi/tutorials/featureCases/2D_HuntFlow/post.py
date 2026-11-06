# post.py: the MHD pressure-drop coefficient K against the analytical value,
# and the velocity profiles across the duct (figures/)
import os

import matplotlib.pyplot as plt

from case import build_case, pressure_drop_coefficient, A, U0, K_REF

FIGDIR = "figures"
TOLERANCE = 0.015   # as tutorials/featureCases/2D_HuntFlow/Alltest (see its README.md)


if __name__ == "__main__":
    os.makedirs(FIGDIR, exist_ok=True)
    case, fluid = build_case()

    # --- K from the pressure-gradient source of meanVelocityForce
    G, K = pressure_drop_coefficient(case.caseFolder)
    error = K / K_REF - 1
    print(f"Pressure gradient G = {G:g} Pa/m")
    print(f"K = G a^2/(mu u0) = {K:.1f}, analytical {K_REF}: {100 * error:+.2f} %")
    print("Within tolerance" if abs(error) <= TOLERANCE else "Out of tolerance",
          f"({100 * TOLERANCE:g} %)")

    # --- Velocity profiles at the end time: across the field (x = 0, through
    # the Hartmann layers) and along it (y = 0, through the side layers)
    endTime = case.settings.endTime
    zc = 0.005
    plt.figure(figsize=(8, 4))
    for (p1, p2, coord, label) in [
        ((-A, 0, zc), (A, 0, zc), 0, "y = 0 (side layers at x = +-a)"),
        ((0, -A, zc), (0, A, zc), 1, "x = 0 (Hartmann layers at y = +-a)"),
    ]:
        points, U = case.sample_over_line(fluid.region, endTime, "U", p1, p2)
        plt.plot(points[:, coord] / A, U[:, 2] / U0, label=label)
    plt.xlabel("position / a")
    plt.ylabel("u_z / u0")
    plt.title(f"2D Hunt flow, Ha = 1000, t = {endTime} s")
    plt.grid(True)
    plt.legend()
    plt.tight_layout()
    plt.savefig(os.path.join(FIGDIR, "fig_results_velocityProfiles.png"))
    plt.close()
