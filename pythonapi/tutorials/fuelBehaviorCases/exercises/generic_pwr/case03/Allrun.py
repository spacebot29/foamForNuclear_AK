# %% [markdown]
# In Case 3, we increase the complexity of our simulation and move to thermo-mechanics by activating the mechanical solver. The code now solves also for the radial displacement, following the 1.5D approximation in small strain, and the gap size changes over time due to thermal expansion. For this reason, we also include a gap model and related BC to include the effect of the changing gap size on the temperature distribution. Then, in Case 3a, we apply a single but important modification: starting from Case 3, we apply the isotropic cracking model so that the presence of cracks in the fuel pellet which affects the fuel stress state can be taken into account.

# **Tasks**:
# - Keep geometry, mesh, LHGR, materials from Case 2.
# - Switch `fuelOuter` and `cladInner` to a **fuel-rod gap** BC that couples to the evolving gap (named `fuelRodGap`).
# - Activate mechanics by choosing the `smallStrain` `mechanicsSolver`; enable the **1.5D** approximation via `modifiedPlaneStrain` in rheology options.
# - Apply a `systemPressure` = 10 MPa on the outer cladding surface.
# - Enable `gapGas` model (use the 'FRAPCON' model). 
#   - Initial gas: **He only**, initial pressure of 20 bar.
# - Add a patch probe on `fuelOuter`, to record 'gapWidth' vs time.

# **Deliverables**:
# - Centerline T(t) at `postProcessing/fuelCenterline/0/T`
# - gapWidth(t) at `postProcessing/fuelOuter/0/gapWidth`
# - Radial T(r) profile at selected time: `postProcessing/fuelRadialProfile/##/line_T.xy`
# - Radial σ(r) profile at selected time: `postProcessing/fuelRadialProfile/##/line_sigma.xy`


# %% Imports

import foamForNuclear as ffn
from foamForNuclear import (
    mesh, Model, TimeFolder, Field, Dimension, boundaryConditions as bc, Vector, Probes)
from foamForNuclear.offbeat_lib import materials
from foamForNuclear.offbeat_lib import properties, behaviour, damage, laws
from foamForNuclear.offbeat_lib import offbeat_models
from foamForNuclear import offbeat

import matplotlib.pyplot as plt

# %% [markdown]
# ### 1) Geometry and mesh
# Create a 1D rod mesh with the following spec:
# - No central hole
# - Fuel outer radius: 4.5 mm
# - Gap: 60 μm = 0.06 mm
# - Clad radial width: 700 μm = 0.7 mm
# - 10 pellets × 11 mm = 110 mm fuel column
# - Top plenum: 10 mm
# - Ignore end caps

# %% 
# geometry
fuel_length = 110.0
plenum_length = 10.0

fuel_ri = 0.0
fuel_ro = 4.5

gap = 0.06
clad_thickness = 0.7
clad_ri = fuel_ro + gap        # 4.56 mm
clad_ro = clad_ri + clad_thickness  # 5.26 mm

# discretization
fuel_nr = 30
clad_nr = 10
slices = 1

rod_mesh = mesh.rod_1d(
    fuel_length = fuel_length, plenum_length = plenum_length,
    fuel_ri = fuel_ri, fuel_ro = fuel_ro,  
    clad_ri = clad_ri, clad_ro = clad_ro,
    fuel_nr=fuel_nr, clad_nr=clad_nr, slices=slices,
)

# %% [markdown]
# ### 2) Fields and time folders
# Create Temperature and Displacement fields, as well as the gapGas file, respecting the following specs and add it to the starting time folder (at 0s). 
# 
# For T:
# - Initial uniform temperature $T_0=293K$
# - Cladding outer temperature $T_{c0}=573K$
# - FRAPCON gap conductance model for fuel outer and cladding inner surface. Set a roughness of 2e-6m for the fuel, and of 0.5e-6m for the cladding.
# 
# For D:
# - Initial uniform displacement $D_0=(0 0 0)m$
# - GapContact BC for fuel outer and cladding inner surface, with a 'relaxInterfacePressure' of 0.1 and a 'penaltyFactor' of 0.1
# - Coolant pressure of 1e7Pa on the outer cladding surface
# 
# For gapGas:
# - Atmosphere made only of He
# - Initial pressure of 20 bar

# %%
# create starting time folder (at 0s)
time_0 = TimeFolder(0)

# create fields, with initial conditions
T = Field("T", dimensions=Dimension(default='T'), internalField=293)
D = ffn.Field("D", dimensions=ffn.Dimension(default='D'), internalField=ffn.Vector(0,0,0))

# set thermal boundary conditions on gap surfaces and outer cladding
T.prepare_boundary_field(rod_mesh)
T.set_boundary_condition("fuelOuter", bc.FuelRodGap(value=T.internalField, roughness=2e-6))
T.set_boundary_condition("cladInner", bc.FuelRodGap(value=T.internalField, roughness=0.5e-6))
T.set_boundary_condition("cladOuter", bc.FixedValue(value=573))

# set mechanics boundary conditions on gap surfaces and outer cladding
D.prepare_boundary_field(rod_mesh)
D.set_boundary_condition("fuelOuter", bc.GapContact(value=D.internalField, penaltyFactor=0.1, relaxInterfacePressure=0.1))
D.set_boundary_condition("cladInner", bc.GapContact(value=D.internalField, penaltyFactor=0.1, relaxInterfacePressure=0.1))

coolantPressureList = ffn.Table([
    (0, 1e7),
    (365, 1e7),
], "")
D.set_boundary_condition("cladOuter", bc.CoolantPressure(value=D.internalField, coolantPressureList=coolantPressureList))

# create gap gas file
gapGas = ffn.GapGas(gasPressure=2.0e6)

# add temperature field to time folder
time_0.add_field([T, D, gapGas])

# %% [markdown]
# ### 3) Materials
# Define the two materials, then change the conductivity models in the following ways:
#   - Fuel: k = model named 'UO2MATPRO'. It requires as input the 'densityFraction' of the fuel, which can be kept at 0.95
#   - Cladding: k = 21 W/(m·K)
# Map each material to the correct mesh zone name (e.g., "fuel", "cladding").

# %%
# The 'name' must match a cellZone in the mesh (e.g., "fuel", "cladding").
uo2 = materials.Constant.preset(name="fuel")
uo2.conductivity = materials.properties.conductivity.UO2MATPRO(densityFraction=0.95)
zircaloy = materials.Constant.preset(name="cladding", k=21)

# %% [markdown]
# ### 4) Solver
# Create an OFFBEAT solver with only 
# - heat conduction thermal solver ('solidConduction')
# - small strain mechanics solvdr ('smallStrain')
# - heat source model ('timeDependentLhgr')
# - FRAPCON gapGas model ('FRAPCON')
# 
# Respect the following specs for the linear heat rate (lhgr) during 1 year of operation:
# - Linear ramp-up from 0 to 40 $kW/m$ in 0.04 days (approx. 1 hr)
# - Power-hold at 40 $kW/m$ until 364 days
# - Linear ramp-down from 40 to 0 $kW/m$ in 0.04 days (approx. 1 hr)
# - Cool-down phase until 365 days
#
# For the gapGas model, remember to correctly fill the list of patches that delimit the gap

# %%
# initialize OFFBEAT solver with only solid-conduction and burnup activated
solver = offbeat.OffbeatSolver(
    mesh=rod_mesh,
    thermalSolver=offbeat_models.SolidConductionThermalSolver(),
    mechanicsSolver=offbeat_models.SmallStrainMechanicsSolver(),
    burnup=offbeat_models.FromPowerBurnup()
)

# add heat source model
solver.heatSource = offbeat_models.TimeDependentLhgrHeatSource(
    timePoints=[0, 0.04, 364, 364.04, 365],
    lhgr=[0, 400e2, 400e2, 0, 0],
    axialProfile=offbeat_models.FlatAxialProfileOffbeat(),
    radialProfile=offbeat_models.FlatRadialProfileOffbeat(),,
    materials=("fuel",)
)

# add gapGas model
solver.gapGasModel = offbeat_models.FrapconGapGasModel(
    gapPatches=["fuelOuter", "cladInner"],
    topFuelPatches=["fuelTop"],
    bottomFuelPatches=["fuelBottom"],
)

# add materials
solver.add_material([uo2, zircaloy])

# %% [markdown]
# ## 5) Settings, probe, export, and run
# Copmlete the case by doing the following steps:
# - Create the case model, then add to it the solver and the time folder
# - Adjust time-step settings. Choose 'days' as time unit.
# - Add a probe at (0, 0, 0.055) as well as a radial line at the same axial location
#   to monitor the temperature field.
# - Export the model.
# - Run the simulation.

# %%
# create model and add OFFBEAT solver and time folder
model = Model()
model.add_solver(solver)
model.add_time_folder(time_0)

# adjust time step settings
settings = model.settings
settings.application = 'offbeat'
settings.endTime = 365
settings.deltaT = 0.01
settings.writeControl = 'timeStep'
settings.writeInterval = 1
settings.userTime = 'days'

# Allow time step to vary based on different criteria
settings.adjustTimeStep = True
settings.maxDeltaT = 7
settings.minDeltaT = 0.01
settings.maxRelativeDeltaTIncrease = 1e9 # or any big enough number
settings.minRelativeDeltaTDecrease = 1e9 # or any big enough number
settings.maxRelativePowerIncrease = 1e9 # or any big enough number
settings.maxRelativePowerDecrease = 1e9 # or any big enough number

# Create a probe to register T and Bu
fuelCenterline = Probes(
    name="fuelCenterline",
    fields=['T', 'Bu'],
    probeLocations=[Vector(0, 0, 0.055)],
    enabled=True
)

# fuelRadialProfile = line(
#     name="fuelCenterline",
#     fields=['T'],
#     probeLocations=[Vector(0, 0, 0.055)],
#     enabled=True
# )


#     fuelRadialProfile
#     {
#         type            sets;
#         libs            ("libsampling.so");

#         writeControl    writeTime;
#         interpolationScheme cell;
#         setFormat       raw;

#         sets
#         (
#             line
#             {
#                 type            lineUniform;
#                 axis            distance;
#                 start           (0.0000 0.0 0.055);
#                 end             (0.0045 0.0 0.055);
#                 nPoints         30;
#             }
#         );  

#         fields          (T);      
#     }

settings.add_function_object(fuelCenterline)

# print model info, clean folder and export files
print(model)
ffn.allclean()
model.export_to_openfoam()

# # run
# ffn.run(model=model)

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