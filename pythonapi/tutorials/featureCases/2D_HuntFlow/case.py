#==============================================================================*
# 2D Hunt flow with the Python API: the MHD solver onePhaseMHD on the fully
# developed laminar flow of a liquid metal in a square duct, in a uniform
# magnetic field normal to two of its walls (Hunt, 1965). Hartmann walls
# perfectly conducting, side walls insulating; Ha = 1000.
#
# Python version of tutorials/featureCases/2D_HuntFlow: the case it writes has
# the same dictionaries, entries and values (see README.md).
#==============================================================================*
# %% 0) Imports

import foamForNuclear as ffn
from foamForNuclear import fields, boundaryConditions as bc, solvers, thermo, fvOptions

from mesh import build_mesh, A

# Parameters of the flow
U0 = 0.01           # mean velocity [m/s]
B0 = 3.82           # magnetic field along y [T]: Ha = B0 a sqrt(sigma/mu) = 999.7
SIGMA = 7.89e5      # electrical conductivity of the fluid [S/m]
MU = 1.8e-3         # dynamic viscosity [Pa s]
K_REF = 95860       # analytical K for Hunt's flow at Ha = 1000 (Morozov 2026, Table 4.1)


def build_case(caseFolder: str = "case/"):
    """
    Return the case and the fluid solver.
    """
    # %% 1) Mesh
    fluid_mesh = build_mesh()

    # %% 2) Case and solver
    case = ffn.Case(caseFolder)

    fluid = case.add_solver(solvers.mhd.OnePhaseMHD(mesh=fluid_mesh))

    # %% 3) Fields
    def periodic():
        """Cyclic inlet and outlet: periodic along the flow."""
        return {"inlet": bc.Cyclic(), "outlet": bc.Cyclic()}

    # Mean velocity along z, kept by the meanVelocityForce option below
    U = fields.U(internalField=[0, 0, U0])
    U.boundaryField = periodic() | {
        "vertical_walls": bc.NoSlip(),       # side walls (x = +-a)
        "horizontal_walls": bc.NoSlip(),     # Hartmann walls (y = +-a)
    }

    # Periodic part of the pressure, at level 0 (see README.md)
    p_rgh = fields.p_rgh(internalField=0)
    p_rgh.boundaryField = periodic() | {
        "vertical_walls": bc.FixedFluxPressure(value=0),
        "horizontal_walls": bc.FixedFluxPressure(value=0),
    }

    # p = p_rgh + rho g h, computed by the solver (g = 0 here)
    p = fields.p(internalField=0)
    p.boundaryField = periodic() | {".*": bc.Calculated(value=0)}

    # Not solved (solveEnergy false): only sets the properties
    T = fields.Temperature(internalField=600)
    T.boundaryField = periodic() | {".*": bc.ZeroGradient()}

    # Applied magnetic field [T]
    B = fields.B0(internalField=[0, B0, 0])
    B.boundaryField = periodic() | {
        "vertical_walls": bc.FixedValue(value=[0, B0, 0]),
        "horizontal_walls": bc.FixedValue(value=[0, B0, 0]),
    }

    # Electric potential [V]: insulating side walls, perfectly conducting
    # Hartmann walls (Hunt's flow). For insulating Hartmann walls (Shercliff's
    # flow) use ZeroGradient: the potential then needs the reference of
    # mhdOptions (PotRefCell, PotRefValue).
    Pot = fields.Pot(internalField=0)
    Pot.boundaryField = periodic() | {
        "vertical_walls": bc.ZeroGradient(),
        "horizontal_walls": bc.FixedValue(value=0),
    }

    fluid.fields += [B, p, Pot, p_rgh, T, U]

    # %% 4) Physical properties
    fluid.g = [0, 0, 0]
    fluid.turbulenceProperties.simulationType = "laminar"

    # PbLi-like liquid metal with constant properties
    fluid.thermophysicalProperties = thermo.LiquidPolynomial(
        molWeight=207,
        rho=9402,           # density [kg/m3]
        Cp=192.45,          # [J/kg/K]
        mu=MU,              # dynamic viscosity [Pa s]
        kappa=14.5,         # thermal conductivity [W/m/K]
    )

    # Electrical conductivity sigma(T) = sum a_i T^i [S/m]: constant
    fluid.sigma = solvers.mhd.SigmaModel(sigmaCoeffs=SIGMA)

    # Drives the flow: the pressure-gradient source along z is adjusted at
    # every pressure correction so that the mean velocity is U0. The log
    # prints it ("pressure gradient = ...", in Pa/m); K is computed from it.
    fluid.fvOptions.append(fvOptions.MeanVelocityForce(Ubar=[0, 0, U0]))

    # %% 5) Numerics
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
    fluid.pimpleOptions.nOuterCorrectors = 4
    fluid.pimpleOptions.nCorrectors = 4
    fluid.pimpleOptions.nNonOrthogonalCorrectors = 0
    # p_rgh needs a reference: no boundary fixes its level (periodic duct)
    fluid.pimpleOptions.pRefCell = 0
    fluid.pimpleOptions.pRefValue = 0
    fluid.pimpleOptions.solveEnergy = False

    # Used only if no boundary fixes the level of the potential, e.g. with
    # insulating Hartmann walls
    fluid.mhdOptions.PotRefCell = 0
    fluid.mhdOptions.PotRefValue = 0

    # %% 6) Case settings: 600 time steps, K is then within 0.02 % of its
    # converged value
    case.settings.application = "GeN-Foam"
    case.settings.startFrom = "startTime"
    case.settings.startTime = 0
    case.settings.stopAt = "endTime"
    case.settings.endTime = 30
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

    return case, fluid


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
    case, fluid = build_case()
    case.export_to_openfoam()
