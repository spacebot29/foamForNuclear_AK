"""

"""
#==============================================================================*
# Imports

import os
import sys

import matplotlib.pyplot as plt
import numpy as np

import foamForNuclear as ffn
import foamForNuclear.boundaryConditions as bc
import foamForNuclear.mesh as mesh


#==============================================================================*
# Mesh

# --- Neutronics

nMesh = mesh.BlockMesh(region='neutroRegion')

fuelLength = 1.5
nz = 150

zone0 = nMesh.create_cube('zone0', -0.05, -0.05, 0, 0.05, 0.05, fuelLength, 1, 1, nz)

walls = mesh.Face("walls", boundaryType="wall")
walls.add_sub_face(zone0.frontFace())
walls.add_sub_face(zone0.backFace())
walls.add_sub_face(zone0.leftFace())
walls.add_sub_face(zone0.rightFace())

top = mesh.Face("top")
top.add_sub_face(zone0.topFace())

bottom = mesh.Face("bottom")
bottom.add_sub_face(zone0.bottomFace())

nMesh.add_boundary(walls)
nMesh.add_boundary(top)
nMesh.add_boundary(bottom)


# --- Controller

controllerMesh = mesh.BlockMesh(region='controller')

detector0 = controllerMesh.create_cube(
    'detector0', -0.05, -0.05, fuelLength/2 - 0.1, 0.05, 0.05, fuelLength/2+0.1
)
output_controlRod = controllerMesh.create_cube(
    'output_controlRod', -0.05, -0.05, 0, 0.05, 0.05, fuelLength/nz
)


#==============================================================================*
# Fields

timeFolder0 = ffn.TimeFolder(0)

defaultFlux = ffn.fields.Field("defaultFlux", region=nMesh.region)
defaultFlux.dimensions = ffn.fields.Dimension(default='flux')
defaultFlux.internalField = 1
defaultFlux.set_boundary_condition("walls", bc.ZeroGradient())
defaultFlux.set_boundary_condition("top", bc.FixedValue(0))
defaultFlux.set_boundary_condition("bottom", bc.ZeroGradient())


inputField = ffn.fields.Field("input", region=controllerMesh.region)
inputField.internalField = defaultFlux.internalField

outputField = ffn.fields.Field("controlRodInsertion_y", region=controllerMesh.region)
outputField.internalField = 0

timeFolder0.append(defaultFlux)
timeFolder0.append(inputField)
timeFolder0.append(outputField)


#==============================================================================*
# Solvers

# --- Neutronics

neutronicsSolver = ffn.solvers.NeutronicsSolver(
    region=nMesh.region,
    solver="pointKinetics",
    timeFolder=timeFolder0,
    mesh=nMesh,
    keff=1,
    eigenvalueNeutronics=False,
    fastNeutrons=True
)

pointKineticsData = ffn.nuclearData.PointKineticsData(
    promptGenerationTime=1e-06,
    delayedFractions=[
        7.2315e-05,
        0.000609661,
        0.000471181,
        0.00118907,
        0.000445487,
        9.58515e-05,
    ],
    decayConstants=[
        0.0125371,
        0.0300828,
        0.109879,
        0.325484,
        1.3036,
        9.51817,
    ],
    # feedbackCoeffTFuel=-3e-06
)

pointKineticsData.externalReactivityTimeProfile = ffn.TimeProfile(
    "mesh",
    region=controllerMesh.region,
    regionName="output_controlRod",
    field="controlRodInsertion_y"
)

neutronicsSolver.nuclearData = pointKineticsData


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
        gain=1e-6,
        integrationTimeConstant=10,
        # derivativeTimeConstant=1,
        limiterMax=100e-5,
        limiterMin=-100e-5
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
controllerSolver.add_logic_block(
    ffn.control_blocks.FirstOrder(
        name="smoothedDoublingTime",
        inputRegionType="uniform",
        inputField="doublingTime_y",
        outputRegionType="uniform",
        outputField="smoothedDoublingTime_y",
        gain=1,
        timeConstant=2
    )
)
controllerSolver.add_logic_block(
    ffn.control_blocks.Limiter(
        name="limiter1",
        inputRegionType="uniform",
        inputField="smoothedDoublingTime_y",
        outputRegionType="uniform",
        outputField="limiter_y",
        minimum=0,
        maximum=100
    )
)
controllerSolver.add_logic_block(
    ffn.control_blocks.PIDController( # Set as a Proportional-Integrator controller
        name="pid_doublingTime",
        targetRegionType="value",
        targetField=targetDoublingTime,
        inputRegionType="uniform",
        inputField="limiter_y",
        outputRegionType="uniform",
        outputField="pid_doublingTime_y",
        gain=-1e-7,
        integrationTimeConstant=0.2,
        # derivativeTimeConstant=0.1,
        limiterMax=100e-5,
        limiterMin=10e-5
    )
)
controllerSolver.add_logic_block(
    ffn.control_blocks.MinMax(
        name="minMax1",
        inputRegionTypes=["uniform", "uniform"],
        inputRegionNames=["none", "none"],
        inputFields=["pid_doublingTime_y", "pid_neutronFlux_y"],
        outputRegionType="uniform",
        outputField="min_y",
        comparisonType="minimum"
    )
)
controllerSolver.add_logic_block(
    ffn.control_blocks.FirstOrder(
        name="smoothedControlRodInsertion",
        inputRegionType="uniform",
        inputField="min_y",
        outputRegionType="cellZone",
        outputRegionName="output_controlRod",
        outputField="controlRodInsertion_y",
        gain=1,
        timeConstant=5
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
    solvers=solvers,
    coupling=coupling,
    timeFolders=[timeFolder0]
)

settings = model.settings

settings.application = 'GeN-Foam'
settings.endTime = 1500
settings.deltaT = 1e-9
settings.writeControl = 'adjustableRunTime'
settings.writeInterval = 100
settings.runTimeModifiable = True
settings.adjustTimeStep = True

print(model)

# Export to OpenFOAM
model.export_to_openfoam()


#==============================================================================*
# Run

ffn.run(model, is_preprocessing=True)


#==============================================================================*
# Post-processing

log = model.get_parameters_from_log(
    parameters=[
        # ("power", "power: ", 1),
        ("flux", "Input:  input =", 3),
        ("reactivity", "Output: controlRodInsertion_y = ", 3),
        ("doublingTime", "Output: doublingTime_y = ", 3),
    ]
)

fig, (axFlux, axDoublingTime) = plt.subplots(figsize=(5, 5), dpi=200, nrows=2)
axReactivity = axFlux.twinx()

axFlux.plot(log['time'], log['flux'], label="Flux")
axReactivity.plot(log['time'], [e*1e5 for e in log['reactivity']], label="Reactivity", color='tab:orange')
axFlux.axhline(10, ls='--', color='tab:gray')
axFlux.axhline(targetNeutronFlux, ls='--', color='tab:gray')
axFlux.set_xlabel("Time [s]")
axFlux.set_ylabel("Neutron flux [n/m$^2$/s]")
axFlux.set_yscale('log')
axReactivity.set_ylabel("Reactivity insertion [pcm]")

axDoublingTime.plot(log['time'], log['doublingTime'])
axDoublingTime.axhline(targetDoublingTime, ls='--', color='tab:gray')
axDoublingTime.set_xlabel("Time [s]")
axDoublingTime.set_ylabel("Doubling time [s]")
axDoublingTime.set_yscale('log')

axFlux.legend()
fig.tight_layout()
fig.savefig("fig_results_externalReactivity.png")
plt.close()


#==============================================================================*
