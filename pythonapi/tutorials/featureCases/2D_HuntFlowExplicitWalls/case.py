#==============================================================================*
# 2D Hunt flow with explicit Hartmann walls, with the Python API: the duct of
# 2D_HuntFlow, whose Hartmann walls are a conducting solid region solved by
# electricalConduction. The fluid (onePhaseMHD) and the wall exchange the
# electric potential through electricallyCoupledMixed conditions, in a
# picardLoopNoFluid loop. Conductance ratio c = 1e-3, Ha = 1000.
#
# Python version of tutorials/featureCases/2D_HuntFlowExplicitWalls: the case
# it writes has the same dictionaries, entries and values (see README.md).
#==============================================================================*
# %% 0) Imports

import foamForNuclear as ffn
from foamForNuclear import fields, boundaryConditions as bc, solvers, thermo, fvOptions

from mesh import build_mesh, A, TW

# Parameters of the flow
U0 = 0.01           # mean velocity [m/s]
B0 = 3.82           # magnetic field along y [T]: Ha = 999.7
SIGMA = 7.89e5      # electrical conductivity of the fluid [S/m]
MU = 1.8e-3         # dynamic viscosity [Pa s]
SIGMA_W = 39450     # electrical conductivity of the wall [S/m]: conductance
                    # ratio c = sigma_w tw/(sigma a) = 1e-3
K_REF = 2021        # K for c = 1e-3, Ha = 1000 (Morozov 2026, Table 4.2)


def build_case(caseFolder: str = "case/"):
    """
    Return the case, the fluid solver and the wall solver.
    """
    # %% 1) Meshes
    fluid_mesh, wall_mesh = build_mesh()
    interface = "fluidRegion_to_wallRegion"     # Hartmann walls of the fluid
    wall_interface = "wallRegion_to_fluidRegion"

    # %% 2) Case and solvers
    case = ffn.Case(caseFolder)

    fluid = case.add_solver(solvers.mhd.OnePhaseMHD(mesh=fluid_mesh))
    wall = case.add_solver(solvers.mhd.ElectricalConduction(mesh=wall_mesh))

    # %% 3) Fields of the fluid (as 2D_HuntFlow, with the Hartmann walls
    # coupled to the wall region)
    def periodic():
        """Cyclic inlet and outlet: periodic along the flow."""
        return {"inlet": bc.Cyclic(), "outlet": bc.Cyclic()}

    U = fields.U(internalField=[0, 0, U0])
    U.boundaryField = periodic() | {
        "vertical_walls": bc.NoSlip(),
        interface: bc.NoSlip(),
    }

    p_rgh = fields.p_rgh(internalField=0)
    p_rgh.boundaryField = periodic() | {
        "vertical_walls": bc.FixedFluxPressure(value=0),
        interface: bc.FixedFluxPressure(value=0),
    }

    p = fields.p(internalField=0)
    p.boundaryField = periodic() | {".*": bc.Calculated(value=0)}

    T = fields.Temperature(internalField=600)
    T.boundaryField = periodic() | {".*": bc.ZeroGradient()}

    B = fields.B0(internalField=[0, B0, 0])
    B.boundaryField = periodic() | {
        "vertical_walls": bc.FixedValue(value=[0, B0, 0]),
        interface: bc.FixedValue(value=[0, B0, 0]),
    }

    # Electric potential: insulating side walls; the Hartmann walls are
    # coupled to the potential of the wall region. The wall potential that the
    # fluid receives is relaxed between the sweeps of a time step (IQN-ILS,
    # fluid side only; README.md of the tutorial)
    Pot = fields.Pot(internalField=0)
    Pot.boundaryField = periodic() | {
        "vertical_walls": bc.ZeroGradient(),
        interface: bc.ElectricallyCoupledMixed(Potnbr="Pot", relaxation="IQN-ILS", value=0),
    }

    fluid.fields += [B, p, Pot, p_rgh, T, U]

    # %% 4) Field of the wall: the potential, coupled to the fluid; no current
    # leaves the wall through its outer surfaces and its ends
    Pot_wall = fields.Pot(internalField=0)
    Pot_wall.boundaryField = {
        wall_interface: bc.ElectricallyCoupledMixed(Potnbr="Pot", value=0),
        "outer": bc.ZeroGradient(),
        "ends": bc.ZeroGradient(),
        "frontAndBack": bc.Empty(),
    }
    wall.fields += [Pot_wall]

    # %% 5) Physical properties
    fluid.g = [0, 0, 0]
    fluid.turbulenceProperties.simulationType = "laminar"
    fluid.thermophysicalProperties = thermo.LiquidPolynomial(
        molWeight=207, rho=9402, Cp=192.45, mu=MU, kappa=14.5)
    fluid.sigma = solvers.mhd.SigmaModel(sigmaCoeffs=SIGMA)
    fluid.fvOptions.append(fvOptions.MeanVelocityForce(Ubar=[0, 0, U0]))

    # Conductivity of the wall: constant, so no temperature is needed
    wall.sigma = solvers.mhd.SigmaModel(sigmaCoeffs=SIGMA_W)

    # %% 6) Numerics of the fluid
    fluid.fvSchemes.ddtSchemes['default'] = "backward"

    fluidSolution = ffn.numerics.fvSolution()
    fluidSolution.append("p_rgh", ffn.numerics.fvSolutionSolver(
        solver="GAMG", smoother="DIC", tolerance=1e-8, relTol=0.01))
    fluidSolution.append("p_rghFinal", ffn.numerics.fvSolutionSolver(
        solver="GAMG", smoother="DIC", tolerance=1e-8, relTol=0))
    fluidSolution.append("Pot", ffn.numerics.fvSolutionSolver(
        solver="PCG", preconditioner="DIC", tolerance=1e-10, relTol=0.001))
    fluidSolution.append("PotFinal", ffn.numerics.fvSolutionSolver(
        solver="PCG", preconditioner="DIC", tolerance=1e-10, relTol=0))
    fluidSolution.append('"rho.*"', ffn.numerics.fvSolutionSolver(
        solver="GAMG", smoother="DIC", tolerance=1e-5, relTol=0))
    fluidSolution.add_relaxation_on_equation('"U|UFinal"', 0.7)
    fluidSolution.add_relaxation_on_field('"p_rgh|p_rghFinal"', 0.3)
    fluid.fvSolution = fluidSolution

    fluid.pimpleOptions.momentumPredictor = False
    # One outer corrector per time step: with the wall coupling it reaches
    # the steady state faster than 4
    fluid.pimpleOptions.nOuterCorrectors = 1
    fluid.pimpleOptions.nCorrectors = 4
    fluid.pimpleOptions.nNonOrthogonalCorrectors = 0
    fluid.pimpleOptions.pRefCell = 0
    fluid.pimpleOptions.pRefValue = 0
    fluid.pimpleOptions.solveEnergy = False

    fluid.mhdOptions.PotRefCell = 0
    fluid.mhdOptions.PotRefValue = 0
    # Also solve the potential in the further sweeps of the region loop, so
    # that the electric coupling with the wall is iterated within the step
    fluid.mhdOptions.tightPotentialCoupling = True

    # %% 7) Numerics of the wall: the defaults of ElectricalConduction
    # (steady state; PCG for Pot to 1e-12), and the tight coupling
    wall.options.tightPotentialCoupling = True

    # %% 8) Coupling: the fluid and the wall are solved in turn in each sweep
    # of the loop. The first sweep solves the flow and the potential of the
    # fluid, then the potential of the wall. With tightPotentialCoupling, the
    # further sweeps solve the two potentials again (not the flow).
    # maxResidual 0: every time step makes maxIterations sweeps (README.md)
    loop = ffn.coupling.MultiPhysicsLoop(
        solver="picardLoopNoFluid",
        region="Level_1",
        maxResidual=0,
        maxIterations=6,
        solvers=[fluid, wall],
    )
    case.coupling = ffn.coupling.Coupling(solvers=[loop])

    # %% 9) Case settings: 800 time steps (README.md)
    case.settings.application = "GeN-Foam"
    case.settings.startFrom = "startTime"
    case.settings.startTime = 0
    case.settings.stopAt = "endTime"
    case.settings.endTime = 40
    case.settings.deltaT = 0.05
    case.settings.writeControl = "adjustableRunTime"
    case.settings.writeInterval = 10
    case.settings.purgeWrite = 0
    case.settings.writeFormat = "ascii"
    case.settings.writePrecision = 6
    case.settings.writeCompression = False
    case.settings.timeFormat = "general"
    case.settings.timePrecision = 6
    case.settings.runTimeModifiable = True
    case.settings.adjustTimeStep = False

    return case, fluid, wall


def pressure_drop_coefficient(caseFolder: str = "case/") -> tuple[float, float]:
    """
    Return (G, K): the last pressure gradient G [Pa/m] that meanVelocityForce
    prints in log.GeN-Foam, and the MHD pressure-drop coefficient
    K = G a^2/(mu u0) of Morozov (2026), dp/dz = -(mu u0/a^2) K.
    """
    G = None
    with open(f"{caseFolder}/log.GeN-Foam") as f:
        for line in f:
            if "pressure gradient =" in line:
                G = float(line.split("pressure gradient =")[1].split()[0])
    if G is None:
        raise RuntimeError(f"No 'pressure gradient =' line in {caseFolder}/log.GeN-Foam")
    return G, G * A**2 / (MU * U0)


if __name__ == "__main__":
    # Write the case without running it
    case, fluid, wall = build_case()
    case.export_to_openfoam()
