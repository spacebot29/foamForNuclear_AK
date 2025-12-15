#==============================================================================*
# Imports
#==============================================================================*

import foamForNuclear as ffn

from mesh import build_mesh
from fields import build_fields
from solver import build_solver
from numerics import configure_numerics

#==============================================================================*

ffn.allclean()

mesh = build_mesh()
fields = build_fields(region="fluidRegion")
solver = build_solver(mesh)
configure_numerics(solver)

#==============================================================================*
# Settings
#==============================================================================*

model = ffn.Model()

model.solvers.append(solver)
model.add_field(fields)

settings: ffn.control.ControlDict = model.settings

settings.application = 'GeN-Foam'
settings.endTime = 12
settings.deltaT = 0.001
settings.writeControl = 'adjustableRunTime'
settings.writeInterval = 0.1
settings.writePrecision = 6
settings.timePrecision = 6
settings.runTimeModifiable = True
settings.adjustTimeStep = True
settings.maxDeltaT = 0.01
settings.maxCo = 2
settings.maxCoTwoPhase = 0.25
settings.writeContinuityErrors = True

# print(model)

# Export to OpenFOAM
model.export_to_openfoam()

#==============================================================================*
# Run
#==============================================================================*

ffn.run(model=model, is_preprocessing=True)

#==============================================================================*
# Post-processing
#==============================================================================*

model.plot_slice(
    region=mesh.region,
    time=settings.endTime,
    fieldName='T.liquid',
    cmap='RdBu_r',
    unit='K'
)
model.plot_slice(
    region=mesh.region,
    time=settings.endTime,
    fieldName='T.vapour',
    cmap='RdBu_r',
    unit='K'
)
model.plot_slice(
    region=mesh.region,
    time=settings.endTime,
    fieldName='alpha.liquid',
    cmap='RdBu_r',
    unit='K'
)
model.plot_slice(
    region=mesh.region,
    time=settings.endTime,
    fieldName='alpha.vapour',
    cmap='RdBu_r',
    unit='K'
)
model.plot_animation(
    region=mesh,
    fieldName='alpha.liquid',
    normal='y',
    cmap='RdBu_r',
    unit='K'
)
model.plot_animation(
    region=mesh,
    fieldName='T.liquid',
    normal='y',
    cmap='RdBu_r',
    unit='K'
)
model.plot_animation(
    region=mesh,
    fieldName='T.vapour',
    normal='y',
    cmap='RdBu_r',
    unit='K'
)
model.plot_residuals(
    parameters=["h.liquid", "h.vapour", "p_rgh"],
    title="Thermal-hydraulics"
)


#==============================================================================*
