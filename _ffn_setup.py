import foamForNuclear as ffn
import foamForNuclear.mesh as mesh
import foamForNuclear.porous_medium as porous
import foamForNuclear.numerics as numerics

ffn.allclean()

m = mesh.BlockMesh(region='fluid')

# ── Pipes ──────────────────────────────────────────────────────
pipe1 = m.add_pipe_1D_from_direction(
    name='pipe1',
    originPosition=ffn.common.Vector(0.0, 0.0, 0.0),
    direction=ffn.common.Vector(0.0, 0.0, 1.0),
    length=10.0,
    equivalentHydraulicDiameter=1.0,
    n=10,
    elbowRadius=1.0,
    isAddBoundaryConditions=True,
)

pipe2 = m.add_pipe_1D_from_direction(
    name='pipe2',
    originPosition=pipe1,
    direction=ffn.common.Vector(1.0, 0.0, 0.0),
    length=10.0,
    equivalentHydraulicDiameter=1.0,
    n=10,
    elbowRadius=1.0,
    isAddBoundaryConditions=True,
    loss_coeff=0.0,
)

pipe3 = m.add_pipe_1D_from_direction(
    name='pipe3',
    originPosition=pipe2,
    direction=ffn.common.Vector(0.0, 0.0, 1.0),
    length=10.0,
    equivalentHydraulicDiameter=1.0,
    n=10,
    elbowRadius=1.0,
    isAddBoundaryConditions=True,
    loss_coeff=0.0,
)

# ── External boundary faces ────────────────────────────────────
_inlet_pipe1 = mesh.Face('inlet_pipe1', boundaryType='patch')
_inlet_pipe1.add_sub_face(pipe1.bottomFace())
m.faces.append(_inlet_pipe1)

_outlet_pipe3 = mesh.Face('outlet_pipe3', boundaryType='patch')
_outlet_pipe3.add_sub_face(pipe3.topFace())
m.faces.append(_outlet_pipe3)

# ── Mesh export ─────────────────────────────────────────────────
m.export_to_openfoam()

# ── Boundary conditions ────────────────────────────────────────
# outputDir defaults to '0/fluid' (auto-derived from mesh region)
m.generate_pipe_network_bc(
    isTurbulent=False,
    inletBCs={'inlet_pipe1': {'T': {'type': 'fixedValue', 'params': {'value': 300.0}}, 'U': {'type': 'fixedValue', 'params': {'Ux': 0.0, 'Uy': 0.0, 'Uz': 1.0}}, 'p_rgh': {'type': 'zeroGradient', 'params': {}}, 'k': {'type': 'fixedValue', 'params': {'value': 1e-06}}, 'epsilon': {'type': 'fixedValue', 'params': {'value': 1e-06}}}},
    outletBCs={'outlet_pipe3': {'T': {'type': 'zeroGradient', 'params': {}}, 'U': {'type': 'zeroGradient', 'params': {}}, 'p_rgh': {'type': 'fixedValue', 'params': {'value': 101300.0}}, 'k': {'type': 'zeroGradient', 'params': {}}, 'epsilon': {'type': 'zeroGradient', 'params': {}}}},
)

# ── Solver setup ─────────────────────────────────────────────────
thSolver = ffn.solvers.thermal_hydraulics.OnePhaseThermalHydraulicsSolver(
    region='fluid',
    removeBaffles=False,
    mesh=m,
)
thSolver.fluid.turbulenceProperties.simulationType = 'laminar'

_thermo = ffn.thermo.SodiumConst()
_thermo.molWeight = 22.989769
_thermo.rho = 1000.0
_thermo.Cp = 850.0
_thermo.mu = 0.00018
_thermo.kappa = 65.0
_thermo.Pr = 0.0056664993
thSolver.fluid.thermophysicalProperties = _thermo

# ── Porous structures ───────────────────────────────────────────
_struct0 = porous.Structure(
    zones=['pipe1', 'pipe3'],
    volumeFraction=0.5,
    Dh=1.0
)
thSolver.structures.append(_struct0)
_struct1 = porous.Structure(
    zones=['pipe2'],
    volumeFraction=0.5,
    Dh=1.0
)
_struct1.powerModel = porous.power_models.FixedTemperature(Cp=500.0, T=600.0, powerDensity=1000000.0, rho=7000.0, volumetricArea=25.0)
thSolver.structures.append(_struct1)

# ── Drag models ─────────────────────────────────────────────────
thSolver.fluid_structure.dragModels.append(
    porous.drag.Churchill(surfaceRoughness=1e-05, zones=['pipe1', 'pipe2', 'pipe3'])
)

# ── Heat transfer models ──────────────────────────────────────────
thSolver.fluid_structure.heatTransferModels.append(
    porous.heat_transfer.NusseltReynoldsPrandtlPower(coeff=1.0, const=0.0, expPr=0.8, expRe=0.8, zones=['pipe2'])
)

# ── fvSchemes ─────────────────────────────────────────────────────
thSolver.fvSchemes.d2dt2Schemes["default"]                       = "Euler"
thSolver.fvSchemes.ddtSchemes["default"]                         = "Euler"
thSolver.fvSchemes.gradSchemes["default"]                        = "Gauss linear"
thSolver.fvSchemes.divSchemes["default"]                         = "none"
thSolver.fvSchemes.divSchemes["div(phi,alpha)"]                  = "Gauss upwind"
thSolver.fvSchemes.divSchemes["div(phir,alpha)"]                 = "Gauss upwind"
thSolver.fvSchemes.divSchemes["div(phirb,alpha)"]                = "Gauss linear"
thSolver.fvSchemes.divSchemes["div(rhoPhi,U)"]                   = "Gauss upwind"
thSolver.fvSchemes.divSchemes["div(rhoPhi,T)"]                   = "Gauss upwind"
thSolver.fvSchemes.divSchemes["div(rhoPhi,K)"]                   = "Gauss upwind"
thSolver.fvSchemes.divSchemes["div(phi,p)"]                      = "Gauss upwind"
thSolver.fvSchemes.divSchemes["div(phi,K)"]                      = "Gauss upwind"
thSolver.fvSchemes.divSchemes["div(phi,h)"]                      = "Gauss upwind"
thSolver.fvSchemes.divSchemes["div(phi,k)"]                      = "Gauss upwind"
thSolver.fvSchemes.divSchemes["div(((rho*nuEff)*dev2(T(grad(U)))))"] = "Gauss linear"
thSolver.fvSchemes.divSchemes[r"div\(phi.*,U.*\)"]              = "Gauss upwind"
thSolver.fvSchemes.divSchemes["div(alphaRhoPhi,U)"]             = "Gauss upwind"
thSolver.fvSchemes.divSchemes["div(alphaRhoPhiNu,U)"]           = "Gauss linear"
thSolver.fvSchemes.divSchemes["div(alphaRhoPhi,K)"]             = "Gauss upwind"
thSolver.fvSchemes.divSchemes[r"div\(alphaRhoPhi.*,k.*\)"]      = "Gauss upwind"
thSolver.fvSchemes.divSchemes[r"div\(alphaRhoPhi.*,epsilon.*\)"] = "Gauss upwind"
thSolver.fvSchemes.divSchemes[r"div\(alphaRhoPhi.*,(h|e).*\)"]  = "Gauss upwind"
thSolver.fvSchemes.laplacianSchemes["default"]                   = "Gauss linear uncorrected"
thSolver.fvSchemes.interpolationSchemes["default"]               = "linear"
thSolver.fvSchemes.snGradSchemes["default"]                      = "uncorrected"

# ── fvSolution ────────────────────────────────────────────────────
_sol = numerics.fvSolution()
_p_solver = numerics.fvSolutionSolver(
    solver='PBiCGStab', preconditioner='DIC', tolerance=1e-7, relTol=0)
_sol.append('p_rgh',      _p_solver)
_sol.append('p_rghFinal', _p_solver)
_eh = numerics.fvSolutionSolver(
    solver='smoothSolver', smoother='symGaussSeidel',
    tolerance=1e-7, relTol=0, minIter=0)
_sol.append('e', _eh)
_sol.append('h', _eh)
_sol.append('".*"', numerics.fvSolutionSolver(
    solver='PBiCGStab', preconditioner='diagonal',
    tolerance=1e-7, relTol=0.001))
thSolver.fvSolution = _sol
thSolver.pimpleOptions.pMin = -1e6
thSolver.add_relaxation_on_equation('"U|UFinal"',         0.7)
thSolver.add_relaxation_on_equation('"h|hFinal"',         0.5)
thSolver.add_relaxation_on_field(   '"p_rgh|p_rghFinal"', 0.3)

# ── PIMPLE options ────────────────────────────────────────────────
thSolver.pimpleOptions.nCorrectors            = 4
thSolver.pimpleOptions.nOuterCorrectors        = 4
thSolver.pimpleOptions.momentumMode           = "cellCentered"
thSolver.pimpleOptions.correctUntilConvergence = True

# ── Case / controlDict ────────────────────────────────────────────
model = ffn.Case()
model.solvers.append(thSolver)

settings = model.settings
settings.application          = 'GeN-Foam'
settings.startFrom            = 'latestTime'
settings.endTime              = 1000.0
settings.deltaT               = 0.001
settings.adjustTimeStep       = True
settings.maxCo                = 20.0
settings.maxDeltaT            = 150.0
settings.writeControl         = 'adjustableRunTime'
settings.writeInterval        = 250.0
settings.purgeWrite           = 0
settings.writeFormat          = 'ascii'
settings.writePrecision       = 6
settings.writeCompression     = False
settings.timeFormat           = 'general'
settings.timePrecision        = 6
settings.runTimeModifiable    = True

model.export_to_openfoam()