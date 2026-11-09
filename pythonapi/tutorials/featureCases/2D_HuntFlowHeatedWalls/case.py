#==============================================================================*
# 2D Hunt flow with heated walls, with the Python API: the duct of
# 2D_HuntFlowExplicitWalls, whose Hartmann walls are heated on one side and
# cooled on the other. Three regions: the fluid (onePhaseMHD, with its energy
# equation), the heat conduction in the walls (OFFBEAT, extendedThermoMechanics,
# k_w(T) polynomial and a volumetric heat source in the heated wall) and the
# electric potential in the walls (electricalConduction, sigma_w(T)). The wall
# temperature is mapped to the electrical region at each sweep of a
# picardLoopNoFluid loop.
#
# Python version of tutorials/featureCases/2D_HuntFlowHeatedWalls: the case it
# writes has the same dictionaries, entries and values (see README.md).
#==============================================================================*
# %% 0) Imports

import math

import foamForNuclear as ffn
from foamForNuclear import (
    fields, boundaryConditions as bc, solvers, thermo, fvOptions, functions, offbeat_lib
)
from foamForNuclear.offbeat_lib import materials

from mesh import build_mesh, A, TW, FLUID, WALL_TM, WALL_E

# Flow (as 2D_HuntFlowExplicitWalls)
U0 = 0.01           # mean velocity [m/s]
B0 = 3.82           # magnetic field along y [T]: Ha = 999.7
SIGMA = 7.89e5      # electrical conductivity of the fluid [S/m]
MU = 1.8e-3         # dynamic viscosity [Pa s]

# Heat (illustrative values, README.md)
CP_FACTOR = 1e-3    # heat capacities 1000 times smaller than the physical
                    # ones: a short thermal transient, the same steady state
KAPPA = 14.5        # thermal conductivity of the fluid [W/m/K]
Q3 = 5e8            # heat source of the heated wall [W/m3]
T0 = 600            # temperature of the outer face of the cooled wall [K]
K_W = [22, 0.0105]  # k_w(T) = 22 + 0.0105 T [W/m/K]
SIGMA_W = [63120, -39.45]   # sigma_w(T) = 39450 (1 - 1e-3 (T - 600)) [S/m]


def build_case(caseFolder: str = "case/"):
    """
    Return the case, the fluid solver, the thermal wall solver and the
    electrical wall solver.
    """
    # %% 1) Meshes
    fluid_mesh, wallTM_mesh, wallE_mesh = build_mesh()
    fluid_heated = f"{FLUID}_to_heatedWall"     # Hartmann walls of the fluid
    fluid_cooled = f"{FLUID}_to_cooledWall"
    wall_heated = f"heatedWall_to_{FLUID}"      # interfaces of the walls
    wall_cooled = f"cooledWall_to_{FLUID}"

    # %% 2) Case and solvers
    case = ffn.Case(caseFolder)

    fluid = case.add_solver(solvers.mhd.OnePhaseMHD(mesh=fluid_mesh))
    wallTM = case.add_solver(solvers.Offbeat(
        mesh=wallTM_mesh, globalOptions=None, sliceMapper=None))
    wallE = case.add_solver(solvers.mhd.ElectricalConduction(mesh=wallE_mesh))

    # %% 3) Fields of the fluid (as 2D_HuntFlowExplicitWalls, with the
    # Hartmann walls split into the heated and the cooled one)
    def periodic():
        """Cyclic inlet and outlet: periodic along the flow."""
        return {"inlet": bc.Cyclic(), "outlet": bc.Cyclic()}

    U = fields.U(internalField=[0, 0, U0])
    U.boundaryField = periodic() | {
        "vertical_walls": bc.NoSlip(),
        fluid_heated: bc.NoSlip(),
        fluid_cooled: bc.NoSlip(),
    }

    p_rgh = fields.p_rgh(internalField=0)
    p_rgh.boundaryField = periodic() | {
        "vertical_walls": bc.FixedFluxPressure(value=0),
        fluid_heated: bc.FixedFluxPressure(value=0),
        fluid_cooled: bc.FixedFluxPressure(value=0),
    }

    p = fields.p(internalField=0)
    p.boundaryField = periodic() | {".*": bc.Calculated(value=0)}

    # Temperature: insulated side walls; temperature and heat flux continuous
    # with the thermal wall region at the Hartmann walls (the patches are
    # mapped to it)
    T = fields.Temperature(internalField=T0)
    T.boundaryField = periodic() | {
        "vertical_walls": bc.ZeroGradient(),
        fluid_heated: bc.TurbulentTemperatureCoupledBaffleMixed(value=T0),
        fluid_cooled: bc.TurbulentTemperatureCoupledBaffleMixed(value=T0),
    }

    B = fields.B0(internalField=[0, B0, 0])
    B.boundaryField = periodic() | {
        "vertical_walls": bc.FixedValue(value=[0, B0, 0]),
        fluid_heated: bc.FixedValue(value=[0, B0, 0]),
        fluid_cooled: bc.FixedValue(value=[0, B0, 0]),
    }

    # Electric potential: insulating side walls; the Hartmann walls are
    # coupled to the potential of the electrical wall region. The patches are
    # mapped to the thermal wall region, so the potential names its own
    # neighbour (own sampling). The wall potential that the fluid receives is
    # relaxed between the sweeps of a time step (IQN-ILS, fluid side only;
    # README.md of the tutorial)
    Pot = fields.Pot(internalField=0)
    Pot.boundaryField = periodic() | {
        "vertical_walls": bc.ZeroGradient(),
        fluid_heated: bc.ElectricallyCoupledMixed(
            Potnbr="Pot", relaxation="IQN-ILS", value=0,
            sampleRegion=WALL_E, samplePatch=wall_heated),
        fluid_cooled: bc.ElectricallyCoupledMixed(
            Potnbr="Pot", relaxation="IQN-ILS", value=0,
            sampleRegion=WALL_E, samplePatch=wall_cooled),
    }

    fluid.fields += [B, p, Pot, p_rgh, T, U]

    # %% 4) Field of the thermal wall: coupled to the fluid; the outer face of
    # the heated wall and the ends are insulated, the outer face of the cooled
    # wall is at T0
    T_wall = fields.Temperature(internalField=T0)
    T_wall.boundaryField = {
        wall_heated: bc.TurbulentTemperatureCoupledBaffleMixed(
            value=T0, kappaMethod="lookup", kappa="k"),
        wall_cooled: bc.TurbulentTemperatureCoupledBaffleMixed(
            value=T0, kappaMethod="lookup", kappa="k"),
        "heatedWall_outer": bc.ZeroGradient(),
        "cooledWall_outer": bc.FixedValue(value=T0),
        "ends": bc.ZeroGradient(),
        "frontAndBack": bc.Empty(),
    }
    wallTM.fields += [T_wall]

    # %% 5) Fields of the electrical wall: the potential, coupled to the
    # fluid (no current leaves the wall elsewhere), and the temperature,
    # mapped from the thermal wall at each sweep (it sets sigma_w(T))
    insulated = {
        "heatedWall_outer": bc.ZeroGradient(),
        "cooledWall_outer": bc.ZeroGradient(),
        "ends": bc.ZeroGradient(),
        "frontAndBack": bc.Empty(),
    }
    Pot_wall = fields.Pot(internalField=0)
    Pot_wall.boundaryField = {
        wall_heated: bc.ElectricallyCoupledMixed(Potnbr="Pot", value=0),
        wall_cooled: bc.ElectricallyCoupledMixed(Potnbr="Pot", value=0),
    } | insulated
    T_wallE = fields.Temperature(internalField=T0)
    T_wallE.boundaryField = {
        wall_heated: bc.ZeroGradient(),
        wall_cooled: bc.ZeroGradient(),
    } | insulated
    wallE.fields += [Pot_wall, T_wallE]

    # %% 6) Physical properties
    fluid.g = [0, 0, 0]
    fluid.turbulenceProperties.simulationType = "laminar"
    fluid.thermophysicalProperties = thermo.LiquidPolynomial(
        molWeight=207, rho=9402, Cp=192.45 * CP_FACTOR, mu=MU, kappa=KAPPA)
    fluid.sigma = solvers.mhd.SigmaModel(sigmaCoeffs=SIGMA)
    fluid.fvOptions.append(fvOptions.MeanVelocityForce(Ubar=[0, 0, U0]))

    # Thermal wall: OFFBEAT heat conduction, no mechanics; the heat source in
    # the cells of the heated wall; the same material in the two walls
    wallTM.writeFields = ["T"]
    wallTM.thermalSolver = offbeat_lib.thermal_solver.SolidConduction(heatFluxSummary=True)
    wallTM.mechanicsSolver = offbeat_lib.mechanics_solver.Constant()
    wallTM.heatSource = offbeat_lib.heat_source.TimeDependentVhgr(
        timePoints=[0, 1e6], vhgr=[Q3, Q3], materials=["heatedWall"])
    for zone in ("heatedWall", "cooledWall"):
        wallTM.materials.append(materials.Constant(
            name=zone,
            conductivity=materials.properties.conductivity.Polynomial(coeffs=K_W),
            density=7750,
            heatCapacity=650 * CP_FACTOR,
            YoungModulus=2e11,
            PoissonRatio=0.3,
            thermalExpansion=1e-5,
            Tref=300,
            emissivity=0,
        ))

    # Electrical wall: sigma_w(T), with T mapped from the thermal wall
    wallE.sigma = solvers.mhd.SigmaModel(sigmaCoeffs=SIGMA_W)

    # %% 7) Numerics of the fluid (as 2D_HuntFlowExplicitWalls, plus the
    # energy equation)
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
    # Energy: the further sweeps of the region loop (h) need not converge
    # fully, the first one (hFinal, last PIMPLE iteration) does
    fluidSolution.append("h", ffn.numerics.fvSolutionSolver(
        solver="PBiCGStab", preconditioner="DILU", tolerance=1e-12, relTol=0.01))
    fluidSolution.append("hFinal", ffn.numerics.fvSolutionSolver(
        solver="PBiCGStab", preconditioner="DILU", tolerance=1e-12, relTol=0))
    fluidSolution.append('"rho.*"', ffn.numerics.fvSolutionSolver(
        solver="GAMG", smoother="DIC", tolerance=1e-5, relTol=0))
    fluidSolution.add_relaxation_on_equation('"U|UFinal"', 0.7)
    fluidSolution.add_relaxation_on_field('"p_rgh|p_rghFinal"', 0.3)
    fluid.fvSolution = fluidSolution

    fluid.pimpleOptions.momentumPredictor = False
    fluid.pimpleOptions.nOuterCorrectors = 1
    fluid.pimpleOptions.nCorrectors = 4
    fluid.pimpleOptions.nNonOrthogonalCorrectors = 0
    fluid.pimpleOptions.pRefCell = 0
    fluid.pimpleOptions.pRefValue = 0
    # Energy equation: heat conduction from the heated wall to the cooled one
    fluid.pimpleOptions.solveEnergy = True

    fluid.mhdOptions.PotRefCell = 0
    fluid.mhdOptions.PotRefValue = 0
    fluid.mhdOptions.tightPotentialCoupling = True

    # %% 8) Numerics of the thermal wall: one solution of T per call (the
    # loop iterates the coupling); the flux of T for the heat-flux summary
    wallTM.fvSchemes.gradSchemes['default'] = "Gauss linear"
    wallTM.fvSchemes.snGradSchemes['default'] = "corrected"
    wallTM.fvSchemes.fluxRequired.pop('default', None)
    wallTM.fvSchemes.fluxRequired.pop('D', None)
    wallTM.fvSchemes.fluxRequired['T'] = ""
    for scheme in ('div(flux,P)', 'div(fuelDisp)', 'div(CRDisp)'):
        wallTM.fvSchemes.divSchemes.pop(scheme, None)
    wallTMSolution = ffn.numerics.fvSolution()
    wallTMSolution.append('"(T|TFinal)"', ffn.numerics.fvSolutionSolver(
        solver="PCG", preconditioner="DIC", tolerance=1e-12, relTol=0))
    wallTM.fvSolution = wallTMSolution
    wallTM.stressAnalysis = offbeat_lib.misc.StressAnalysis(
        nCorrectors=1, maxOuterIter=1, relT=1e-6)

    # %% 9) Numerics of the electrical wall: the defaults of
    # ElectricalConduction, and the tight coupling
    wallE.options.tightPotentialCoupling = True

    # %% 10) Coupling: the three regions are solved in turn in each sweep of
    # the loop; with tightPotentialCoupling, the further sweeps solve the
    # potentials and the two temperatures again (not the flow).
    # maxResidual 0: every time step makes maxIterations sweeps (README.md)
    loop = ffn.coupling.MultiPhysicsLoop(
        solver="picardLoopNoFluid",
        region="Level_1",
        maxResidual=0,
        maxIterations=6,
        solvers=[fluid, wallTM, wallE],
    )
    case.coupling = ffn.coupling.Coupling(solvers=[loop])
    # At the start of each sweep, the temperature of wallTM is copied to wallE
    case.coupling.add_field_transfer(wallTM, wallE, "T", "T", mapMethod="mapNearest")

    # %% 11) Case settings: 800 time steps (README.md)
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

    # %% 12) Function objects: the wall temperature solution at every time
    # step (postProcessing/wallTM/<name>/0/)
    def wall_value(name, patch, field="T"):
        fo = functions.SurfaceFieldValue(
            name=name, fields=[field], operation="areaAverage", log=False,
            writeFields=False, writeControl="timeStep", writeInterval=1,
            region=WALL_TM, regionType="patch", regionName=patch, scaleFactor=None)
        fo.libs = "fieldFunctionObjects"
        fo["writePrecision"] = 12
        return fo
    powerHeatSource = functions.VolFieldValue(
        name="powerHeatSource", fields=["Q"], operation="volIntegrate", log=False,
        writeFields=False, writeControl="timeStep", writeInterval=1,
        region=WALL_TM, regionType="all", scaleFactor=None)
    powerHeatSource["writePrecision"] = 12
    case.add_function_object([
        wall_value("TheatedOuter", "heatedWall_outer"),
        wall_value("TheatedInterface", wall_heated),
        wall_value("TcooledInterface", wall_cooled),
        wall_value("qCooledOuter", "cooledWall_outer", "heatFlux"),
        powerHeatSource,
    ])

    return case, fluid, wallTM, wallE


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


def analytical_temperatures() -> dict[str, float]:
    """
    The steady 1-D solution (README.md): heat flux q'' = q''' tw through the
    fluid and the cooled wall; in the walls, the Kirchhoff variable
    Phi(T) = k0 T + k1 T^2/2 of k_w(T) = k0 + k1 T. Returns the temperatures
    of the interfaces (`T_cooled_interface`, `T_heated_interface`), the peak
    temperature `T_peak` (outer face of the heated wall) [K], and the heat
    flux `q` [W/m2].
    """
    k0, k1 = K_W
    q = Q3 * TW

    def Phi(T):
        return k0 * T + 0.5 * k1 * T * T

    def Tinv(F):
        return (-k0 + math.sqrt(k0 * k0 + 2 * k1 * F)) / k1

    Tic = Tinv(Phi(T0) + q * TW)
    Tih = Tic + q * 2 * A / KAPPA
    Tp = Tinv(Phi(Tih) + Q3 * TW * TW / 2)
    return {"T_cooled_interface": Tic, "T_heated_interface": Tih, "T_peak": Tp, "q": q}


if __name__ == "__main__":
    # Write the case without running it
    case, fluid, wallTM, wallE = build_case()
    case.export_to_openfoam()
