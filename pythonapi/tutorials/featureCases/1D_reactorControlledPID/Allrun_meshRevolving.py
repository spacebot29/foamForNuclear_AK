"""

"""
#==============================================================================*
# Imports

import sys

import matplotlib.pyplot as plt
import numpy as np

import foamForNuclear as ffn
import foamForNuclear.boundaryConditions as bc
import foamForNuclear.mesh as mesh

#==============================================================================*

# ffn.allclean()

rpm = 2*np.pi / 60
deg = np.pi / 180

#==============================================================================*
# Mesh

width = 0.4
thicknessAbsorber = 0.04
innerRadius = 0.1
outerRadius = innerRadius + thicknessAbsorber
arcAbsorber = 90
height = 0.1
x, y = 0, 0
ntCenter, nxEdge, nz = 30, 20, 1


# --- Neutronics

nMesh = mesh.BlockMesh(region='neutroRegion')

(centerBlock_1, frontBlock_1, rightBlock_1, backBlock_1, leftBlock_1) = nMesh.create_cylinder_along_z(
    name='center',
    radius=innerRadius,
    lowZ=0, highZ=height,
    nx=ntCenter, ny=ntCenter, nz=nz,
    x=x, y=y
)

(absorber, perimeter_1, perimeter_2, perimeter_3) = nMesh.create_sectorized_ring_along_z(
    sectorNames=["center", "center", "absorber", "center"],
    sectorAngleSpans=[arcAbsorber, 90, 90],
    sectorNt=[ntCenter, ntCenter, ntCenter, ntCenter],
    innerRadius=innerRadius,
    outerRadius=outerRadius,
    lowZ=0, highZ=height,
    nr=10,
    nz=nz,
    angleStart=-arcAbsorber/2,
    x=x, y=y
)

(
    frontBlock_3, backRightBlock_3, frontRightBlock_3, backBlock_3,
    backLeftBlock_3, frontLeftBlock_3, leftBlock_3, rightBlock_3
) = nMesh.create_cube_with_hole_along_z(
    "core",
    lowX=-width/2, highX=width/2,
    lowY=-width/2, highY=width/2,
    lowZ=0, highZ=height,
    radius=outerRadius,
    nx=nxEdge, ny=nxEdge, nz=nz, nt=ntCenter,
    # isAddAllBC=True
)

(coreBackLeftBlock_4, coreFrontLeftBlock_4, coreLeftBlock_4) = nMesh.extrude_left(
    [backLeftBlock_3, frontLeftBlock_3, leftBlock_3],
    "core",
    dx=1.3*width,
    nx=20
)


allCells = [
    centerBlock_1, frontBlock_1, rightBlock_1, backBlock_1, leftBlock_1,
    absorber, perimeter_1, perimeter_2, perimeter_3,
    frontBlock_3, backRightBlock_3, frontRightBlock_3, backBlock_3,
    backLeftBlock_3, frontLeftBlock_3, leftBlock_3, rightBlock_3,
    coreBackLeftBlock_4, coreFrontLeftBlock_4, coreLeftBlock_4
]



innerBaffle0 = mesh.Face(
    name="innerBaffle0",
    boundaryType="cyclicAMI",
    inGroups=['baffles'],
    extraParameters={
        'matchTolerance': 0.0001,
        'neighbourPatch': 'innerBaffle1',
        'transform': 'noOrdering',
    }
)
innerBaffle0.add_sub_face(absorber.leftFace())
innerBaffle0.add_sub_face(perimeter_1.leftFace())
innerBaffle0.add_sub_face(perimeter_2.leftFace())
innerBaffle0.add_sub_face(perimeter_3.leftFace())

innerBaffle1 = mesh.Face(
    name="innerBaffle1",
    boundaryType="cyclicAMI",
    inGroups=['baffles'],
    extraParameters={
        'matchTolerance': 0.0001,
        'neighbourPatch': 'innerBaffle0',
        'transform': 'noOrdering',
    }
)
innerBaffle1.add_sub_face(frontBlock_1.frontFace())
innerBaffle1.add_sub_face(rightBlock_1.rightFace())
innerBaffle1.add_sub_face(backBlock_1.backFace())
innerBaffle1.add_sub_face(leftBlock_1.leftFace())


outerBaffle0 = mesh.Face(
    name="outerBaffle0",
    boundaryType="cyclicAMI",
    inGroups=['baffles'],
    extraParameters={
        'matchTolerance': 0.0001,
        'neighbourPatch': 'outerBaffle1',
        'transform': 'noOrdering',
    }
)
outerBaffle0.add_sub_face(absorber.rightFace())
outerBaffle0.add_sub_face(perimeter_1.rightFace())
outerBaffle0.add_sub_face(perimeter_2.rightFace())
outerBaffle0.add_sub_face(perimeter_3.rightFace())

outerBaffle1 = mesh.Face(
    name="outerBaffle1",
    boundaryType="cyclicAMI",
    inGroups=['baffles'],
    extraParameters={
        'matchTolerance': 0.0001,
        'neighbourPatch': 'outerBaffle0',
        'transform': 'noOrdering',
    }
)
outerBaffle1.add_sub_face(frontBlock_3.backFace())
outerBaffle1.add_sub_face(backBlock_3.frontFace())
outerBaffle1.add_sub_face(leftBlock_3.rightFace())
outerBaffle1.add_sub_face(rightBlock_3.leftFace())


rightWall = mesh.Face("rightWall", boundaryType="wall")
walls = mesh.Face("walls", boundaryType="wall")

for cell in [frontBlock_3, frontRightBlock_3, frontLeftBlock_3, coreFrontLeftBlock_4]:
    walls.add_sub_face(cell.frontFace())
for cell in [backRightBlock_3, backBlock_3, backLeftBlock_3, coreBackLeftBlock_4]:
    walls.add_sub_face(cell.backFace())
for cell in [backRightBlock_3, frontRightBlock_3, rightBlock_3]:
    rightWall.add_sub_face(cell.rightFace())
for cell in [coreBackLeftBlock_4, coreFrontLeftBlock_4, coreLeftBlock_4]:
    walls.add_sub_face(cell.leftFace())

top = mesh.Face("top")
bottom = mesh.Face("bottom")
for cell in allCells:
    top.add_sub_face(cell.topFace())
    top.add_sub_face(cell.bottomFace())

nMesh.add_boundary(walls)
nMesh.add_boundary(rightWall)
nMesh.add_boundary(top)
nMesh.add_boundary(bottom)
nMesh.add_boundary(innerBaffle0)
nMesh.add_boundary(innerBaffle1)
nMesh.add_boundary(outerBaffle0)
nMesh.add_boundary(outerBaffle1)


# --- Controller

controllerMesh = mesh.BlockMesh(region='controller')

detector0 = controllerMesh.create_cube(
    'detector0', -width/2, -0.05, 0, -width/2+0.01, 0.05, height
)
output_controlRod = controllerMesh.create_cube(
    'output_controlRod', -width, -width/2, 3*height, -width + 0.01, width/2, 3*height+width
)


#==============================================================================*
# Fields

timeFolder0 = ffn.TimeFolder(0)

defaultFlux = ffn.fields.Field("defaultFlux", region=nMesh.region)
defaultFlux.dimensions = ffn.fields.Dimension(default='flux')
defaultFlux.internalField = 1
defaultFlux.set_boundary_condition("rightWall", bc.FixedValue(0))
defaultFlux.set_boundary_condition("walls", bc.ZeroGradient())
defaultFlux.set_boundary_condition("top", bc.ZeroGradient())
defaultFlux.set_boundary_condition("bottom", bc.ZeroGradient())
defaultFlux.set_boundary_condition("baffles.*", bc.CyclicAMI())


inputField = ffn.fields.Field("input", region=controllerMesh.region)
inputField.internalField = defaultFlux.internalField

outputField = ffn.fields.Field("controlDrumOrientation_y", region=controllerMesh.region)
outputField.internalField = 0

timeFolder0.append(defaultFlux)
timeFolder0.append(inputField)
timeFolder0.append(outputField)


#==============================================================================*
# Solvers

# --- Neutronics

neutronicsSolver = ffn.solvers.NeutronicsSolver(
    region=nMesh.region,
    solver="diffusionNeutronics",
    mesh=nMesh,
    timeFolder=timeFolder0,
    isMeshMotion=True,
    power=10,
    eigenvalueNeutronics=False
)


# Add idxField to visualize cellZones, not used in calculations
idxField = neutronicsSolver.create_zone_field(nMesh.cellZones)
timeFolder0.append(idxField)


print(f"List of require fields: {neutronicsSolver.get_required_fields()}")

# neutronicsSolver.fvSchemes.ddtSchemes['default'] = 'steadyState'

nuclearData = neutronicsSolver.nuclearData

refState = ffn.nuclearData.NuclearDataState(
    name="reference",
    zones=[
        ffn.nuclearData.NuclearDataZone(
            "core",
            fuelFraction=0.4,
            removalXS=[5.0082],
            nuFissionXS=[5.5675],
            powerXS=[1],
            scatteringMatrixP0=[[0.1]],
            discFactor=[1],
            chiPrompt=[1],
            chiDelayed=[1],
            inverseVelocity=[7.1e-08],
            diffusionCoefficient=[0.1275],
            integralFlux=[1],
            decayConstant=[
                0.0125371, 0.0300828, 0.109879,
                0.325484, 1.3036, 9.51817
            ],
            delayedFraction=[
                7.2315e-05, 0.000609661, 0.000471181,
                0.00118907, 0.000445487, 9.58515e-05
            ],
        ),
        ffn.nuclearData.NuclearDataZone(
            "absorber",
            fuelFraction=0,
            removalXS=[100],
            nuFissionXS=[0],
            powerXS=[0],
            scatteringMatrixP0=[[0.1]],
            discFactor=[1],
            chiPrompt=[0],
            chiDelayed=[0],
            inverseVelocity=[7.1e-08],
            diffusionCoefficient=[0.01275],
            integralFlux=[1],
            decayConstant=[
                0.0125371, 0.0300828, 0.109879,
                0.325484, 1.3036, 9.51817
            ],
            delayedFraction=[
                7.2315e-05, 0.000609661, 0.000471181,
                0.00118907, 0.000445487, 9.58515e-05
            ],
        ),
        ffn.nuclearData.NuclearDataZone(
            "center",
            fuelFraction=0,
            removalXS=[1.0082],
            nuFissionXS=[0],
            powerXS=[0],
            scatteringMatrixP0=[[0.1]],
            discFactor=[1],
            chiPrompt=[0],
            chiDelayed=[0],
            inverseVelocity=[7.1e-08],
            diffusionCoefficient=[0.1275],
            integralFlux=[1],
            decayConstant=[
                0.0125371, 0.0300828, 0.109879,
                0.325484, 1.3036, 9.51817
            ],
            delayedFraction=[
                7.2315e-05, 0.000609661, 0.000471181,
                0.00118907, 0.000445487, 9.58515e-05
            ],
        )
    ]
)

nuclearData.add_state(refState)

rotationSpeed = 2 * rpm # rad/s

neutronicsSolver.dynamicMeshDict.motionSolver = "multiSolidBodyMotionSolver"

for cellZoneName in ['absorber', 'center']:

    # neutronicsSolver.dynamicMeshDict.add_rotating_motion(
    #     cellZoneName,
    #     omega=rotationSpeed
    # )

    neutronicsSolver.dynamicMeshDict.add_motion(
        ffn.mesh.dicts.TimeProfileMotion(
            name=cellZoneName,
            positionTimeProfile=ffn.TimeProfile(
                type='mesh',
                region=controllerMesh.region,
                regionName="output_controlRod",
                field="controlDrumOrientation_y"
            ),
            motionType='rz'
        )
    )


# --- Controller

controllerSolver = ffn.solvers.ControllerSolver(
    region=controllerMesh.region,
    mesh=controllerMesh
)

targetNeutronFlux = 1000
targetDoublingTime = 30 # s

controllerSolver.add_logic_block(
    ffn.control_blocks.TimeProfile(
        name="neutronFlux_u",
        outputRegionType="uniform",
        outputField="neutronFlux_u",
        timeProfile=ffn.TimeProfile(
            type="table",
            table=[
                (300, 10),
                (301, targetNeutronFlux),
                (1000, targetNeutronFlux),
                (1001, 10),
            ]
        )
    )
)
controllerSolver.add_logic_block(
    ffn.control_blocks.PIDController( # Set as a Proportional-Integrator controller
        name="pid_neutronFlux",
        targetRegionType="uniform",
        targetField="neutronFlux_u",
        inputRegionType="cellZone",
        inputRegionName="detector0",
        inputField="input",
        outputRegionType="uniform",
        outputField="pid_neutronFlux_y",
        gain=1,
        integrationTimeConstant=10,
        # derivativeTimeConstant=1,
        limiterMax=180,
        limiterMin=0
    )
)
controllerSolver.add_logic_block(
    ffn.control_blocks.DoublingTime(
        name="doublingTime1",
        inputRegionType="cellZone",
        inputRegionName="detector0",
        inputField="input",
        outputRegionType="uniform",
        outputField="doublingTime_y",
    )
)
# controllerSolver.add_logic_block(
#     ffn.control_blocks.FirstOrder(
#         name="smoothedDoublingTime",
#         inputRegionType="uniform",
#         inputField="doublingTime_y",
#         outputRegionType="uniform",
#         outputField="smoothedDoublingTime_y",
#         gain=1,
#         timeConstant=2
#     )
# )
# controllerSolver.add_logic_block(
#     ffn.control_blocks.Limiter(
#         name="limiter1",
#         inputRegionType="uniform",
#         inputField="smoothedDoublingTime_y",
#         outputRegionType="uniform",
#         outputField="limiter_y",
#         minimum=0,
#         maximum=100
#     )
# )
# controllerSolver.add_logic_block(
#     ffn.control_blocks.PIDController( # Set as a Proportional-Integrator controller
#         name="pid_doublingTime",
#         targetRegionType="value",
#         targetField=targetDoublingTime,
#         inputRegionType="uniform",
#         inputField="limiter_y",
#         outputRegionType="uniform",
#         outputField="pid_doublingTime_y",
#         gain=-1e-7,
#         integrationTimeConstant=0.2,
#         # derivativeTimeConstant=0.1,
#         limiterMax=180,
#         limiterMin=0
#     )
# )
# controllerSolver.add_logic_block(
#     ffn.control_blocks.MinMax(
#         name="minMax1",
#         inputRegionTypes=["uniform", "uniform"],
#         inputRegionNames=["none", "none"],
#         inputFields=["pid_doublingTime_y", "pid_neutronFlux_y"],
#         outputRegionType="uniform",
#         outputField="min_y",
#         comparisonType="minimum"
#     )
# )
controllerSolver.add_logic_block(
    ffn.control_blocks.FirstOrder(
        name="smoothedControlRodOrientation",
        inputRegionType="uniform",
        # inputField="min_y",
        inputField="pid_neutronFlux_y",
        outputRegionType="cellZone",
        outputRegionName="output_controlRod",
        outputField="controlDrumOrientation_y",
        gain=1,
        timeConstant=1
    )
)


#==============================================================================*
# Coupling

solvers = ffn.solvers.Solvers([controllerSolver, neutronicsSolver])

coupling = ffn.coupling.Coupling(solvers=solvers)

coupling.add_field_transfer(neutronicsSolver, controllerSolver, 'flux0', 'input')


#==============================================================================*
# Settings

model = ffn.Case(
    # caseFolder="test_ctrlRod",
    timeFolders=[timeFolder0],
    solvers=solvers,
    coupling=coupling
)

settings = model.settings

settings.application = 'GeN-Foam'
settings.endTime = 300
settings.deltaT = 2e-2
settings.maxDeltaT = 0.05
settings.writeControl = 'adjustableRunTime'
settings.writeInterval = 10 # 0.1
settings.runTimeModifiable = True
# settings.adjustTimeStep = True
settings.maxPowerVariation = 0.05

print(model)


# Export to OpenFOAM
model.export_to_openfoam()

ffn.run_preprocessing(model, isCheckMesh=True)

model.plot_mesh(region=nMesh, fieldName=idxField.name, cmap="tab10", show_edges=True, limits=[0.5, 10.5])
# model.plot_mesh(region=nMesh, fieldName=idxField.name, cmap="tab10", show_edges=True, normal='z', limits=[0.5, 10.5])

# model.plot_mesh(region=nMesh, show_edges=True)
# model.plot_mesh(region=nMesh, normal='z', show_edges=True)

# sys.exit(0)


#==============================================================================*
# Run

ffn.run(model)


#==============================================================================*
# Post-processing

try:
    print(f"keff = {model.keff()}")
except:
    pass
# model.plot_boundary(region="neutroRegion", boundaryName=walls.name)


# Plot time evolution
#--------------------

log = model.get_parameters_from_log(
    parameters=[
        # ("keff", "keff_ = ", 2),
        # ("power", "power: ", 1),
        ("flux", "Input:  input =", 3),
        ("orientation", "Output: controlRodOrientation_y = ", 3),
        ("doublingTime", "Output: doublingTime_y = ", 3),
    ]
)

fig, (axFlux, axDoublingTime) = plt.subplots(figsize=(5, 5), dpi=200, nrows=2)
axOrientation = axFlux.twinx()

axFlux.plot(log['time'], log['flux'], label="Flux")
axOrientation.plot(log['time'], log['orientation'], label="Control Drum orientation", color='tab:orange')
axFlux.axhline(10, ls='--', color='tab:gray')
axFlux.axhline(targetNeutronFlux, ls='--', color='tab:gray')
axFlux.set_xlabel("Time [s]")
axFlux.set_ylabel("Neutron flux [n/m$^2$/s]")
axFlux.set_yscale('log')
axOrientation.set_ylabel("Control drum orientation [deg]")

axDoublingTime.plot(log['time'], log['doublingTime'])
axDoublingTime.axhline(targetDoublingTime, ls='--', color='tab:gray')
axDoublingTime.set_xlabel("Time [s]")
axDoublingTime.set_ylabel("Doubling time [s]")
axDoublingTime.set_yscale('log')

axFlux.legend()
fig.tight_layout()
fig.savefig("fig_results_controlDrumOrientation.png")
plt.close()

for variableName, ylabel in [
    # ('keff',    r"$k_{eff}$"),
    # ('power',   "Power [W]")
]:
    fig, ax = plt.subplots(figsize=(5, 4), dpi=200)
    ax.plot(log['time'], log[variableName])
    # ax.axvline(x=tStart, alpha=0.4, color="tab:grey")
    # ax.axvline(x=tEnd, alpha=0.4, color="tab:grey")
    ax.set_xlabel("Time [s]")
    ax.set_ylabel(ylabel)
    fig.tight_layout()
    fig.savefig(f"fig_results_{variableName}.png")
    plt.close()


# Plot animations
#----------------

for fieldName, colormap, unit, limits in [
    ("flux0",           "Blues_r",  "n/m2/s",   [0, 110]),
    ("powerDensity",    "inferno",  "W/m3",     [0, 280]),
]:
    model.plot_animation(
        region=nMesh,
        fieldName=fieldName,
        cmap=colormap,
        unit=unit,
        fps=10,
        normal="z",
        # show_edges=True,
        # limits=limits
    )


# Plot mesh snapshot
#-------------------

model.plot_mesh(
    region=nMesh,
    time=settings.endTime,
    fieldName="flux0",
    cmap="Blues_r",
    show_edges=False
)


# Plot axial distributions
#-------------------------

# timeSteps = model.get_time_steps()

# for fieldName, ylabel in [
#     ("powerDensity",    "Power density [W/m$^3$]"),
#     ("flux0",           "Neutron flux [n/m$^2$/s]")
# ]:
#     fig, ax = plt.subplots(figsize=(5, 4), dpi=200)

#     for t in timeSteps[::3]:
#         try:
#             points, data = model.sample_over_line(
#                 region=nMesh.region,
#                 time=t,
#                 fieldName=fieldName,
#                 point1=(-1.5 * width, 0, height/2),
#                 point2=(width/2, 0, height/2),
#             )
#             xRange = [p[0] for p in points]

#             ax.plot(xRange, data, label=f"{rotationSpeed * t / deg:g} deg")
#         except:
#             pass

#     for x in [-outerRadius, -innerRadius, innerRadius, outerRadius]:
#         ax.axvline(x=x, color='tab:grey', alpha=0.4)

#     ax.set_xlabel("X position [m]")
#     ax.set_ylabel(ylabel)
#     ax.set_xlim((-1.5 * width, width/2))
#     ax.set_ylim(0)
#     ax.legend()
#     fig.tight_layout()
#     fig.savefig(f"fig_results_axialDist_{fieldName}.png")
#     plt.close()


#==============================================================================*
