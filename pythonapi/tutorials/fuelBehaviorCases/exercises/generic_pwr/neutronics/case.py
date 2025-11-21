############################################################
# %% Imports
############################################################
import foamForNuclear as ffn
import matplotlib.pyplot as plt
import numpy as np

############################################################
# %% Main parameters
############################################################
mm = 1e-3

fuel_length      = 1.0 * mm
fuel_ri          = 0.0   * mm
fuel_ro          = 4.65   * mm

fuel_nr = 1000
slices  = 1

# Power profile (days, W/m)
time_pts_days = [0, 1096]
lhgr_W_per_m  = [60e3, 60e3]

############################################################
# %% 1) Geometry and mesh
############################################################
rod_mesh = ffn.mesh.rod_1d(
    fuel_length=fuel_length, 
    fuel_ri=fuel_ri, 
    fuel_ro=fuel_ro,
    fuel_nr=fuel_nr,
    fuel_grading_nr=0.1,
    slices=slices,
    layout="fuel_only"
)

############################################################
# %% 2) Field & BCs
############################################################
neutronFlux = ffn.fields.NeutronFlux0(internalField=0.0)
neutronFlux.set_boundary_condition("fuelOuter", ffn.boundaryConditions.FixedValue(value=1))

############################################################
# %% 3) Materials (constant k)
############################################################
uo2 = ffn.offbeat_lib.materials.UO2.preset_lwr(name="fuel", enrichment=0.046)

############################################################
# %% 4) Solver: thermal only + LHGR heat source
############################################################
solver = ffn.solvers.offbeat.OffbeatSolver(mesh=rod_mesh)

solver.neutronicsSolver = ffn.offbeat_lib.offbeat_models.DiffusionNeutronicsSolver()
solver.burnup           = ffn.offbeat_lib.offbeat_models.LassmannBurnup(convergencePrecision=1e-6)
solver.sliceMapper      = ffn.offbeat_lib.offbeat_models.AutoAxialSliceMapper()

solver.heatSource       = ffn.offbeat_lib.offbeat_models.TimeDependentLhgrHeatSource(
    timePoints=time_pts_days,
    lhgr=lhgr_W_per_m,
    axialProfile=ffn.offbeat_lib.offbeat_models.FlatAxialProfileOffbeat(),
    radialProfile=ffn.offbeat_lib.offbeat_models.FlatRadialProfileOffbeat(),
    materials=("fuel",)
)

solver.add_material([uo2])

solver.stressAnalysis.maxOuterIter = 1

############################################################
# %% 5) Settings, probe, export, run
############################################################
model = ffn.Model(settings=ffn.control.ControlDictOffbeat())
model.add_solver(solver)
model.add_field(neutronFlux)

settings = model.settings
settings.application   = 'offbeat'
settings.endTime       = 600
settings.deltaT        = 1
settings.writeControl  = 'timeStep'
settings.writeInterval = 100
settings.userTime      = 'days'

settings.adjustableTimeStep             = False
# settings.maxDeltaT                  =1
# settings.minDeltaT                  = 0.01
# settings.maxRelativeDeltaTIncrease  = 1e9
# settings.minRelativeDeltaTDecrease  = 1e9
# settings.maxRelativePowerIncrease   = 1e9
# settings.maxRelativePowerDecrease   = 1e9

fuelCenterline = ffn.functions.Probes(
    name="fuelCenterline",
    fields=['Bu', 'T'],
    probeLocations=[ffn.Vector(0.0, 0.0, fuel_length/2)],  # NOTE: in meters;
    enabled=True
)

radialProfile = ffn.functions.Graph(
    name="radialProfile",
    start=ffn.Vector(fuel_ri, 0.0, fuel_length/2),
    end=ffn.Vector(fuel_ro, 0.0,  fuel_length/2),
    fields=["D", "Bu", "T", "N_U", "N_U235", "N_U238", "N_Pu238", "N_Pu239", "N_Pu240", "N_Pu241", "N_Pu242"],
    nPoints=fuel_nr,
    writeControl = "timeStep"
)

volAverage = ffn.functions.VolFieldValue(
    name="volAverage",
    fields=["D", "Bu", "T", "N_U", "N_U235", "N_U238", "N_Pu238", "N_Pu239", "N_Pu240", "N_Pu241", "N_Pu242"],
    operation="volAverage",
    regionName="fuel"
)

sumFields = ffn.functions.VolFieldValue(
    name="sum",
    fields=["N_U", "N_U235", "N_U238", "N_Pu238", "N_Pu239", "N_Pu240", "N_Pu241", "N_Pu242"],
    operation="volIntegrate",
    regionName="fuel"
)

model.add_function_object([fuelCenterline, radialProfile, volAverage, sumFields])

print(model)
ffn.allclean()
model.export_to_openfoam()

ffn.run_preprocessing(model=model)
ffn.run(model=model)

# %% 6) Post-processing
############################################################

lastTime = model.get_time_steps()[-1]

for fieldName in ['Bu']:
    model.plot_mesh(
        region=rod_mesh,
        time=lastTime,
        fieldName=fieldName,
        cmap="RdBu_r",
        normal='y',
        scalingVector=[1, 1, 1]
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
fig.savefig("fig_center.png")

# #========

# Extract data radial profile
volAverageData, volAverageTimes = volAverage.read_from_case(startTime="0")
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
fig.savefig("fig_radial_Bu.png")

# #========

sum_data, sum_times = sumFields.read_from_case(startTime="0")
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
fig.savefig("fig_N_evolution.png")

