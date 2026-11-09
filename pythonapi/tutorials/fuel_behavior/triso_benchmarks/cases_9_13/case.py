"""
CRP-6 in-pile cases 9-13 (IAEA TECDOC-1674 §9.3): full 1D particle, mean
geometry, with gas pressure from SCIANTIX fission gas and Proksch CO
(gapTRISO), and the Weibull failure probability of SiC and IPyC on the
maximum tangential stress with the median strength (German model, TECDOC
eq. 9.1).

Benchmark simplifications (§9.3.2): uniform constant temperature (thermal
solver `constant`), buffer without swelling or creep and disconnected from
kernel and IPyC (zero-width gaps, no contact; free volume = IPyC cavity -
kernel - buffer solid via gapOverlap), gas pressure on the kernel and the
IPyC, kernel swelling (solid, Frapcon) and densification active.
"""

from foamForNuclear import (
    mesh, functions, fields, boundaryConditions as bc, offbeat_lib as offbeat)
from foamForNuclear.case import OffbeatCase
from foamForNuclear.offbeat_lib import materials, behaviour, laws
from foamForNuclear.offbeat_lib.materials import properties as mat_props
from foamForNuclear.offbeat_lib.materials.models import ActinideDict
from foamForNuclear.common import SciantixDict, Vector

from _config import (
    CASES as _CASES, SWELLING, PYC_E, PYC_NU, SIC_E, SIC_NU,
    P_AMBIENT, UO2_TD, DAY, power_density, fast_flux)

um = 1e-6
wedge_angle = 0.25  # deg


def layers_of(cfg):
    """(cellZone, outer radius in um, radial cells)"""
    r = cfg["kernelDiameter"]/2.0
    out = [("Kernel", r, 20)]
    for name, n in [("Buffer", 20), ("IPyC", 12), ("SiC", 12), ("OPyC", 12)]:
        r += cfg[name]
        out.append((name, r, n))
    return out


def _pyc(name, cfg, T, E=PYC_E):
    return materials.PyC(
        name=name, Tref=T,
        density=cfg["rho" + name], conductivity=4.0, emissivity=1.0,
        YoungModulus=E, PoissonRatio=PYC_NU,
        thermalExpansion=mat_props.thermal_expansion.Constant(value=5.5e-6, Tref=T),
        swelling=behaviour.swelling.PyCCorrelation(**SWELLING[cfg["swelling"]]),
        constitutiveLaw=laws.MisesPlasticCreep(
            yieldStress=laws.yield_stress.Constant(sigmaY=1e60),
            creep=laws.creep.ConstantPrincipalStress(
                creepCoefficient=cfg["creep"],
                poissonRationForCreep=cfg["creepNu"]),
        ),
    )


def build_case(case_id: str = "case_10", endTime: float = None,
               opycCracked: bool = False):
    cfg = _CASES[case_id]
    T = cfg["T"]
    tEnd = cfg["efpd"]*DAY
    layers = layers_of(cfg)

    # %% Mesh: zero-width gaps kernel/buffer and buffer/IPyC
    sphere_mesh = mesh.sphere_1d(
        wedge_angle=wedge_angle, scale=um, inner_radius=0.0, layers=layers,
        gaps=[("Kernel", "kernelOuter", "bufferInner"),
              ("Buffer", "bufferOuter", "ipycInner")],
    )

    # %% Fields: T is held at the irradiation temperature (no gap conductance)
    Tfield = fields.Temperature(
        internalField=T,
        boundaryField=dict(
            kernelOuter=bc.FixedValue(value=T),
            bufferInner=bc.FixedValue(value=T),
            bufferOuter=bc.FixedValue(value=T),
            ipycInner=bc.FixedValue(value=T),
            outer=bc.FixedValue(value=T),
        )
    )

    # Buffer disconnected from kernel and IPyC: free buffer surfaces, no
    # contact. The cavity gas fills the open buffer pores, so it loads both the
    # kernel and the IPyC
    free = dict(value=[0, 0, 0], traction=Vector(0, 0, 0), pressure=0.0)
    D = fields.Displacement(
        internalField=[0, 0, 0],
        boundaryField=dict(
            kernelOuter=bc.GapPressure(value=[0, 0, 0]),
            bufferInner=bc.TractionDisplacement(**free),
            bufferOuter=bc.TractionDisplacement(**free),
            ipycInner=bc.GapPressure(value=[0, 0, 0]),
            outer=bc.TractionDisplacement(
                value=[0, 0, 0], traction=Vector(0, 0, 0), pressure=P_AMBIENT),
        )
    )

    gap_gas = fields.GapGas(gasPressure=P_AMBIENT)

    # %% Materials
    kernel = materials.UO2(
        name="Kernel", Tref=T,
        enrichment=cfg["enrichment"], rGrain=5e-6,
        densityFraction=cfg["rhoKernel"]/UO2_TD, theoreticalDensity=UO2_TD,
        oxygenMetalRatio=cfg["OU"], carbonMetalRatio=cfg["CU"],
        # Solid fission-product swelling only: the SCIANTIX gas swelling
        # coupling stops converging after ~4 days in case 11 (1608 K)
        swelling=behaviour.swelling.UO2Frapcon(gasSwelling=False),
        densification=behaviour.densification.UO2Frapcon(
            resinteringDensityChange=0.3),
    )
    kernel.isotopes = {
        "U": ActinideDict(
            ratioOverMetal=1.0, massNumbers=[235, 238],
            weightFractions=[cfg["enrichment"], 1 - cfg["enrichment"]],
        )
    }

    # Free on both sides: the buffer stiffness (PARFUME) loads neither layer
    buffer = materials.Buffer(
        name="Buffer", Tref=T, density=cfg["rhoBuffer"], emissivity=1.0,
    )

    sic = materials.Constant(
        name="SiC", Tref=T,
        density=3200.0, heatCapacity=1.0, conductivity=1.0, emissivity=0.0,
        YoungModulus=SIC_E, PoissonRatio=SIC_NU, thermalExpansion=4.9e-6,
    )

    # %% Case and physics
    case = OffbeatCase(case_id, mesh=sphere_mesh)

    case.thermalSolver   = offbeat.thermal_solver.Constant()
    case.mechanicsSolver = offbeat.mechanics_solver.LargeStrainTotLag(
        cylindricalStress=True, strainTensor="Hencky")
    case.rheology        = offbeat.rheology.Standard(thermalExpansion=False)
    case.burnup          = offbeat.burnup.FromPower()

    # Constant fission rate, 1 h ramp at the start
    q = power_density(cfg)
    case.heatSource = offbeat.heat_source.TimeDependentVhgr(
        timePoints=[0.0, 3600.0, 1e10], vhgr=[0.0, q, q], materials=["Kernel"])

    phi = fast_flux(cfg)
    case.fastFlux = offbeat.fast_flux.TimeDependentAxialProfile(
        timePoints=[0.0, 1e10], fastFlux=[phi, phi],
        materials=[name for (name, _, _) in layers],
    )

    # Buffer pores = buffer volume - buffer mass/theoretical density
    case.gapGasModel = offbeat.gap_gas.TRISO(
        gapPatches=["kernelOuter", "bufferInner", "bufferOuter", "ipycInner"],
        gapVolumeOffset=0.0,
        gasReserveVolume=0.0,
        gasReserveTemperature=T,
        equationOfState="RedlichKwong",
        # UCO: the carbide phase takes up the oxygen, no CO
        COProductionModel="none" if cfg["CU"] > 0 else "Proksch",
        # Free surfaces may move past each other (kernel swelling)
        gapOverlap=True,
    )

    case.fissionGasRelease = offbeat.fgr.SCIANTIX(
        SCIANTIX=SciantixDict(
            iverification=0,
            igrain_growth=1,
            iinert_gas_behavior=1,
            igas_diffusion_coefficient=1,
            iintra_bubble_evolution=1,
            ibubble_radius=1,
            iresolution_rate=1,
            itrapping_rate=1,
            inucleation_rate=1,
            isolver=1,
            iformat_output=1,
            # Pastore et al. 2015
            igrain_boundary_vacancy_diffusion_coefficient=2,
            igrain_boundary_behaviour=1,
            igrain_boundary_micro_cracking=1,
            igrain_recrystallization=0,
            ifuel_reactor_type=0,
            igas_effective_coefficient=1,
            igas_sweeping=1,
        )
    )

    # A radially cracked OPyC carries no hoop stress: modulus 1000x lower
    E_OPyC = PYC_E*1e-3 if opycCracked else PYC_E
    case.materials = [kernel, buffer, _pyc("IPyC", cfg, T), sic,
                      _pyc("OPyC", cfg, T, E_OPyC)]
    case.fields = [Tfield, gap_gas, D]

    # %% Settings
    case.solver.stressAnalysis.D = [1e-9, 1, 1e-9]
    case.solver.stressAnalysis.absErrD = 1e-11

    # Damps the pressure/free-volume oscillation at high pressure (case 12)
    case.solver.fvSolution.relaxationFactors["fields"]["D"] = 0.5

    case.settings.endTime       = endTime if endTime is not None else tEnd
    case.settings.deltaT        = 1.0
    case.settings.writeControl  = "runTime"
    case.settings.writeInterval = tEnd/10

    case.settings.adjustableTimeStep        = True
    case.settings.minDeltaT                 = 1.0
    # Early PyC swelling: at most 0.007e25 n/m2 fast fluence per step
    case.settings.maxDeltaT                 = 7e18/phi
    case.settings.maxRelativeDeltaTIncrease = 1e9
    case.settings.minRelativeDeltaTDecrease = 1e9
    case.settings.maxRelativePowerIncrease  = 1e9
    case.settings.maxRelativePowerDecrease  = 1e9
    # Constant power: the burnup limit is not needed for accuracy; creep 1e-4
    # keeps the peak PyC stress within 0.2 % of a 3x finer step
    case.settings.maxBurnupIncrease         = 1.0
    case.settings.maxAverageCreep           = 1e-4
    case.settings.maxMaximumCreep           = 1e-4
    case.settings.maxFGR                    = 1e-8

    # %% Function objects
    # Coating profile: a midPoint line stops at the gap patches, so it starts
    # just inside the IPyC
    r_ipyc = layers[1][1]*um
    r_out = layers[-1][1]*um
    case.functions = [
        functions.Graph(
            name="radialProfile",
            start=[r_ipyc + 0.01*um, 0.0, 0.0], end=[r_out, 0.0, 0.0],
            graph_type="midPoint",
            fields=["T", "sigma"], nPoints=200, axis="x",
            writeControl="timeStep",
            interpolationScheme="cellPointFace",
        ),
        # German model: tangential stress, maximum over the layer, median
        # strength (TECDOC eq. 9.1); maximum principal stress for comparison
        functions.WeibullFailure(name="weibullFailure", layers={
            "SiC": dict(weibullModulus=cfg["sicModulus"],
                        strength=cfg["sicStrength"]*1e6,
                        method="maxStress", strengthDefinition="median",
                        stressComponent="tangential"),
            "IPyC": dict(weibullModulus=cfg["pycModulus"],
                         strength=cfg["pycStrength"]*1e6,
                         method="maxStress", strengthDefinition="median",
                         stressComponent="tangential"),
            "OPyC": dict(weibullModulus=cfg["pycModulus"],
                         strength=cfg["pycStrength"]*1e6,
                         method="maxStress", strengthDefinition="median",
                         stressComponent="tangential"),
        }, interfaces=[("IPyC", "SiC")]),
        functions.WeibullFailure(name="weibullPrincipal", layers={
            "SiC": dict(weibullModulus=cfg["sicModulus"],
                        strength=cfg["sicStrength"]*1e6,
                        method="maxStress", strengthDefinition="median"),
        }),
    ]

    return case, sphere_mesh


if __name__ == "__main__":
    import sys
    build_case(sys.argv[1] if len(sys.argv) > 1 else "case_10")
