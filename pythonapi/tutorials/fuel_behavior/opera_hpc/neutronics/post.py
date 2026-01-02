# postprocess.py
import matplotlib.pyplot as plt
import numpy as np
import os

from case import build_case  # reuse geometry + names

# Make output folder
FIGDIR = "figures"
os.makedirs(FIGDIR, exist_ok=True)


if __name__ == "__main__":
    # Rebuild a "light" case just to get paths/names
    case, rod_mesh = build_case()

    # Build a simple lookup dict: name -> function object
    func_by_name = {f.name: f for f in case.functions}

    fuelCenterline = func_by_name["fuelCenterline"]
    radialProfile  = func_by_name["radialProfile"]
    volAverage     = func_by_name["volAverage"]
    sumFields      = func_by_name["sum"]

    lastTime = case.get_time_steps()[-1]

    for fieldName in ['Bu']:
        case.plot_mesh(
            region=rod_mesh,
            time=lastTime,
            fieldName=fieldName,
            cmap="RdBu_r",
            normal='y',
            scalingVector=[1, 1, 1],
            fig_dir="figures"
        )

    # Extract data from probe
    Bu, points = fuelCenterline.read_from_case(
        startTime=0,
        fieldName="Bu"
    )

    time = [t for t in list(Bu.keys())]
    BuList = [val[0]/1000 for val in Bu.values()]

    fig, axBu = plt.subplots(figsize=(5, 4), dpi=200)

    color = 'tab:red'
    axBu.plot(time, BuList, label= "Burnup", color=color)
    axBu.tick_params(axis='y', labelcolor=color)
    axBu.set_xlabel('Time, days')
    axBu.set_ylabel('Burnup, MWd/kg', color=color)

    fig.legend()

    fig.tight_layout()
    fig.savefig(f"{FIGDIR}/fig_center.png")

    # #========

    # Extract data radial profile
    volAverageData, volAverageTimes = volAverage.read_from_case(
        startTime="0"
    )
    avg_bu = np.array(volAverageData["Bu"])
    avg_U_235 = volAverageData["N_U235"]
    avg_Pu_239 = volAverageData["N_Pu239"]

    data, locations = radialProfile.read_from_case(
        startTime=0
    )

    radial_Bu = [x/avg_bu[-1] for x in data["Bu"][lastTime]]
    radial_U_235 = [x/avg_U_235[-1] for x in data["N_U235"][lastTime]]
    radial_Pu_239 = [x/avg_Pu_239[-1] for x in data["N_Pu239"][lastTime]]
    radial_locations = [r*1000 for r in locations]

    fig, axBu = plt.subplots(figsize=(5, 4), dpi=200)

    axBu.plot(radial_locations, radial_Bu, label= "Bu", color='tab:red')
    axBu.plot(radial_locations, radial_U_235, label= "U_235", color='tab:blue')
    axBu.plot(radial_locations, radial_Pu_239, label= "Pu_239", color='tab:brown')
    axBu.tick_params(axis='y', labelcolor=color)
    axBu.set_xlabel('Radial locations, mm')
    axBu.set_ylabel('Normalized profile', color=color)

    fig.legend()

    fig.tight_layout()
    fig.savefig(f"{FIGDIR}/fig_radial_Bu.png")

    # #========

    sum_data, sum_times = sumFields.read_from_case(
        startTime="0"
    )
    n_u_over_time = [(235*0.045 + 238*0.955)*elem for elem in sum_data["N_U"]]
    n_u235_over_time = [235*elem for elem in sum_data["N_U235"]]
    n_pu238_over_time = [238*elem for elem in sum_data["N_Pu238"]]
    n_pu239_over_time = [239*elem for elem in sum_data["N_Pu239"]]
    n_pu240_over_time = [240*elem for elem in sum_data["N_Pu240"]]
    n_pu241_over_time = [241*elem for elem in sum_data["N_Pu241"]]
    n_pu242_over_time = [242*elem for elem in sum_data["N_Pu242"]]
    n_pu_over_time = [sum(x) for x in zip(n_pu238_over_time, n_pu239_over_time, n_pu240_over_time, n_pu241_over_time, n_pu242_over_time)]
    n_HM_over_time = [sum(x) for x in zip(n_pu238_over_time, n_pu239_over_time, n_pu240_over_time, n_pu241_over_time, n_pu242_over_time, n_u_over_time)]

    n_u235_normalized = [
        n / n_HM_over_time[0] 
        for n in n_u235_over_time
    ]
    n_pu239_normalized = [
        n / n_HM_over_time[0] 
        for n in n_pu239_over_time
    ]
    n_pu240_normalized = [
        n / n_HM_over_time[0] 
        for n in n_pu240_over_time
    ]
    n_pu241_normalized = [
        n / n_HM_over_time[0] 
        for n in n_pu241_over_time
    ]
    n_pu242_normalized = [
        n / n_HM_over_time[0] 
        for n in n_pu242_over_time
    ]
    n_pu_normalized = [
        n / n_HM_over_time[0] 
        for n in n_pu_over_time
    ]

    fig, axN = plt.subplots(figsize=(5, 4), dpi=200)

    # grid lines
    axN.grid(True, which="both")

    # ticks on all sides
    axN.tick_params(bottom=True, top=True, left=True, right=True)

    # # bounding box on all sides
    # for spine in ax.spines.values():
    #     spine.set_visible(True)

    axN.plot(avg_bu/1000, n_pu_normalized, label= "Pu_tot")
    axN.plot(avg_bu/1000, n_pu239_normalized, label= "Pu_239")
    axN.plot(avg_bu/1000, n_pu240_normalized, label= "Pu_240")
    axN.plot(avg_bu/1000, n_pu241_normalized, label= "Pu_241")
    axN.plot(avg_bu/1000, n_pu242_normalized, label= "Pu_242")
    axN.tick_params(axis='y', labelcolor=color)
    axN.set_xlabel('Burnup, MWd/kg')
    axN.set_ylabel('At./At.HM', color=color)
    axN.set_xlim(0, 50)

    fig.legend()

    fig.tight_layout()
    fig.savefig(f"{FIGDIR}/fig_N_evolution.png")

