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
output_pid1 = controllerMesh.create_cube(
    'output_pid1', -0.05, -0.05, 0, 0.05, 0.05, fuelLength/nz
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

defaultExternalSourceFlux = ffn.fields.Field("defaultExternalSourceFlux", region=nMesh.region)
defaultExternalSourceFlux.dimensions = ffn.fields.Dimension(length='-3', time='-1')
defaultExternalSourceFlux.internalField = 0
defaultExternalSourceFlux.set_boundary_condition("walls", bc.FixedValue(0))
defaultExternalSourceFlux.set_boundary_condition("top", bc.FixedValue(0))
defaultExternalSourceFlux.set_boundary_condition("bottom", bc.FixedValue(0))


inputField = ffn.fields.Field("input", region=controllerMesh.region)
inputField.internalField = defaultFlux.internalField

outputField = ffn.fields.Field("pid_y", region=controllerMesh.region)
outputField.internalField = 0

timeFolder0.append(defaultFlux)
timeFolder0.append(defaultExternalSourceFlux)
timeFolder0.append(inputField)
timeFolder0.append(outputField)


#==============================================================================*
# Solvers

# --- Neutronics

neutronicsSolver = ffn.solvers.NeutronicsSolver(
    region=nMesh.region,
    solver="diffusionNeutronics",
    mesh=nMesh,
    keff=1,
    eigenvalueNeutronics=False,
    externalSourceNeutronics=True
)

# External source modulation time profile via the output of the PID controller
source_table = ffn.TimeProfile(
    'mesh',
    region=controllerMesh.region,
    regionName="output_pid1",
    field="pid_y"
)
neutronicsSolver.externalSource.externalSourceModulationTimeProfile = source_table

neutronicsSolver.setFieldsDict.add_default_values(defaultExternalSourceFlux, 0)
neutronicsSolver.setFieldsDict.add_box_to_cell(
    fieldValues=[(defaultExternalSourceFlux, 1)],
    lowCorner=ffn.common.Vector(-10, -10, -10),
    highCorner=ffn.common.Vector(10, 10, fuelLength/nz)
)

refState = ffn.nuclearData.NuclearDataState(
    name="reference",
    zones=[
        ffn.nuclearData.NuclearDataZone(
            "zone0",
            fuelFraction=0.4,
            removalXS=[5.0082],
            nuFissionXS=[5.5675/2],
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
        )
    ]
)

neutronicsSolver.nuclearData.add_state(refState)


# --- Controller

controllerSolver = ffn.solvers.ControllerSolver(
    region=controllerMesh.region,
    mesh=controllerMesh
)

targetNeutronFlux = 1e8

controllerSolver.add_logic_block(
    ffn.control_blocks.PIDController( # Set as a Proportional-Integrator controller
        name="pid1",
        targetRegionType="value",
        targetField=targetNeutronFlux,
        inputRegionType="cellZone",
        inputRegionName="detector0",
        inputField="input",
        outputRegionType="cellZone",
        outputRegionName="output_pid1",
        outputField="pid_y",
        gain=10,
        integrationTimeConstant=1,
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
settings.endTime = 1000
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
        ("power", "power: ", 1),
        ("flux", "Input:  input =", 3),
        ("source", "Output: pid_y = ", 3),
    ]
)

fig, axFlux = plt.subplots()
axSource = axFlux.twinx()
axFlux.plot(log['time'], log['flux'], label="Flux")
axSource.plot(log['time'], log['source'], label="Source", color='tab:orange')
axFlux.axhline(targetNeutronFlux, ls='--', color='tab:gray')
axFlux.set_xlabel("Time [s]")
axFlux.set_ylabel("Neutron flux [n/m$^2$/s]")
axSource.set_ylabel("Neutron source [n/m$^3$/s]")
axFlux.legend()
fig.tight_layout()
fig.savefig("fig_results_source.png")
plt.close()


#==============================================================================*
