# ---
# jupyter:
#   jupytext:
#     cell_metadata_filter: title,-all
#     formats: py:percent,ipynb
#     text_representation:
#       extension: .py
#       format_name: percent
#       format_version: '1.3'
#       jupytext_version: 1.18.1
# ---

# %% Imports

import foamForNuclear as ffn
from foamForNuclear import (
    mesh, Model, TimeFolder, fields, boundaryConditions as bc, Vector)
from foamForNuclear import functions
from foamForNuclear.fields import Field, Dimension
from foamForNuclear.functions import Probes
import foamForNuclear
from foamForNuclear.offbeat_lib import materials
from foamForNuclear.offbeat_lib import properties, behaviour, damage, laws
from foamForNuclear.offbeat_lib import offbeat_models
from foamForNuclear.solvers import offbeat

import matplotlib.pyplot as plt

# %% Parameters (edit here)
mm = 1e-3
fuel_length      = 110.0 * mm
plenum_length    = 10.0  * mm
fuel_ri          = 0.0   * mm
fuel_ro          = 4.5   * mm
gap              = 0.06  * mm
clad_thickness   = 0.7   * mm
clad_ri          = fuel_ro + gap
clad_ro          = clad_ri + clad_thickness

fuel_nr = 30
clad_nr = 10
slices  = 1

T0    = 293.0     # K
Tcold = 573.0     # K
h_gap = 5000.0    # W/(m^2 K)

# Power profile (days, W/m)
time_pts_days = [0, 0.04, 364, 364.04, 365]
lhgr_W_per_m  = [0, 40_000, 40_000, 0, 0]

# %% 1) Geometry and mesh
rod_mesh = mesh.rod_1d(
    fuel_length=fuel_length, plenum_length=plenum_length,
    fuel_ri=fuel_ri, fuel_ro=fuel_ro,
    clad_ri=clad_ri, clad_ro=clad_ro,
    fuel_nr=fuel_nr, clad_nr=clad_nr, slices=slices,
)

# %% 2) Field & BCs
time_0 = TimeFolder(0)
T = fields.Temperature(internalField=T0)
T.prepare_boundary_field(rod_mesh)

# Set BC
T.set_boundary_condition(["fuelOuter", "cladInner"], bc.ResistiveGap(value=T.internalField, alpha=h_gap))
T.set_boundary_condition("cladOuter", bc.FixedValue(value=Tcold))

# add temperature field to time folder
time_0.add_field(T)

# %% 3) Materials (constant k)
uo2 = materials.Constant.preset(name="fuel", k=3)
zircaloy = materials.Constant.preset(name="cladding", k=21)

# %% 4) Solver: thermal only + LHGR heat source
solver = offbeat.OffbeatSolver(
    mesh=rod_mesh,
    thermalSolver=offbeat_models.SolidConductionThermalSolver()
)

solver.heatSource = offbeat_models.TimeDependentLhgrHeatSource(
    timePoints=time_pts_days,
    lhgr=lhgr_W_per_m,
    axialProfile=offbeat_models.FlatAxialProfileOffbeat(),
    radialProfile=offbeat_models.FlatRadialProfileOffbeat(),
    materials=("fuel",)
)

solver.add_material([uo2, zircaloy])

# %% 5) Settings, probe, export, run
model = Model(settings=foamForNuclear.control.ControlDictOffbeat())
model.add_solver(solver)
model.add_time_folder(time_0)

settings = model.settings
settings.application   = 'offbeat'
settings.endTime       = 365
settings.deltaT        = 0.01
settings.writeControl  = 'timeStep'
settings.writeInterval = 1
settings.userTime      = 'days'

settings.adjustableTimeStep             = True
settings.maxDeltaT                  = 7
settings.minDeltaT                  = 0.01
settings.maxRelativeDeltaTIncrease  = 1e9
settings.minRelativeDeltaTDecrease  = 1e9
settings.maxRelativePowerIncrease   = 1e9
settings.maxRelativePowerDecrease   = 1e9

fuelCenterline = functions.Probes(
    name="fuelCenterline",
    fields=['T'],
    probeLocations=[Vector(0.0, 0.0, 0.055)],  # NOTE: in meters; ensure your mesh uses SI
    enabled=True
)

# radialProfile = functions.(
#     name="fuelCenterline",
#     fields=['T'],
#     probeLocations=[Vector(0.0, 0.0, 0.055)],  # NOTE: in meters; ensure your mesh uses SI
#     enabled=True
# )

model.add_function_object(fuelCenterline)

print(model)
ffn.allclean()
model.export_to_openfoam()

ffn.run(model=model)

# #==============================================================================*
# # Post-processing

# lastTime = model.get_time_steps()[-1]

# for fieldName in ['T']:
#     model.plot_mesh(
#         region=fuelMesh,
#         time=lastTime,
#         fieldName=fieldName,
#         cmap="RdBu_r",
#         normal='y',
#         scalingVector=scalingVector
#     )

# # Extract data from probe

# T, points = probes.read_from_case(
#     startTime=0,
#     fieldName='T'
# )

# time = [t/24/3600 for t in list(T.keys())]
# Tlist = [val[0] for val in T.values()]

# fig, axT = plt.subplots(figsize=(5, 4), dpi=200)

# color = 'tab:red'
# axT.plot(time, Tlist, label= "Temperature", color=color)
# axT.tick_params(axis='y', labelcolor=color)
# axT.set_xlabel('Time, days')
# axT.set_ylabel('Temperature, K', color=color)

# fig.legend()

# fig.tight_layout()
# fig.savefig("fig_results_T.png")

# #========
