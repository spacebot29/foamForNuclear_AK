"""
Full 1D TRISO particle: UO2 kernel, buffer, buffer-IPyC gap, IPyC, SiC, OPyC.

Large-strain total Lagrangian mechanics (Hencky strain), trisoGap thermal and
contact mechanical BCs on the buffer-IPyC gap (gas pressure on the IPyC only),
gapTRISO internal pressure
(Redlich-Kwong; fission gas from SCIANTIX + CO from Proksch), PARFUME layer models
and Cs, Ag, Kr diffusion through the layers (concentrationCoupled across the gap).
Weibull failure probability of the SiC and IPyC (weibullFailure).
Geometry and irradiation conditions from the dictionary case
tutorials/offbeat/testCases/deprecated/generic_TRISO_1D.

Usage
-----
    python run.py [endTime]     # write and run (endTime in s, default 5e7)
    python post.py              # figure and hand check
    python clean.py
"""

from foamForNuclear import (
    mesh, functions, fields, boundaryConditions as bc, offbeat_lib as offbeat)
from foamForNuclear.case import OffbeatCase
from foamForNuclear.offbeat_lib import materials, behaviour, laws
from foamForNuclear.offbeat_lib import element_transport as et
from foamForNuclear.offbeat_lib.element_transport import diffCoef_models as dm
from foamForNuclear.offbeat_lib.element_transport import yield_models as ym
from foamForNuclear.offbeat_lib.materials import properties as mat_props
from foamForNuclear.offbeat_lib.materials.models import ActinideDict
from foamForNuclear.common import SciantixDict, Vector

um = 1e-6

# %% Parameters
# Layer outer radii (um) and radial cells; zero as-fabricated gap
r_kernel = 251.0
t_buffer = 95.0
t_ipyc   = 41.0
t_sic    = 35.0
t_opyc   = 40.0

layers = [
    ("Kernel", r_kernel, 20),
    ("Buffer", r_kernel + t_buffer, 20),
    ("IPyC",   r_kernel + t_buffer + t_ipyc, 12),
    ("SiC",    r_kernel + t_buffer + t_ipyc + t_sic, 12),
    ("OPyC",   r_kernel + t_buffer + t_ipyc + t_sic + t_opyc, 12),
]

wedge_angle = 0.25       # deg

T0       = 1298.0        # K, initial and outer surface temperature
Tref     = 1298.0        # K, stress-free temperature of all layers
p_outer  = 0.1e6         # Pa
p_gas0   = 0.1e6         # Pa, initial He in buffer pores
end_time = 5e7           # s (~579 d)

# Kernel power: 3e9 W/m3 = 9.375e19 fissions/m3/s at 3.2e-11 J/fission
vhgr_time = [0.0, 3600.0, 4.99964e7, 5e7]
vhgr      = [0.0, 3e9, 3e9, 0.0]

# Fast flux (E > 0.18 MeV), n/cm2/s: 5.2e21 n/cm2 at 5e7 s
fast_flux = 1.04166666666667e14

rho_buffer   = 1050.0    # kg/m3
rhoTD_buffer = 2250.0    # kg/m3
rho_pyc      = 1900.0    # kg/m3
BAF_pyc      = 1.03

# Diffusing fission products (diffusivities and yields as in the IAEA CRP-6
# benchmark cases 4, triso_fp_diffusion)
fission_products = ["Cs", "Ag", "Kr"]

# Weibull failure: SiC as in PARFUME (volume integral, sigma0 in Pa m^(3/m));
# IPyC with the median strength on the maximum stress (CRP-6 cases 9-13)
weibull_layers = {
    "SiC":  dict(weibullModulus=6.0, strength=9.64e6),
    "IPyC": dict(weibullModulus=5.0, strength=200e6,
                 method="maxStress", strengthDefinition="median"),
}


def build_case(
    endTime: float = end_time,
    caseFolder: str = "case",
    mechanicsSolver=None,
):
    """mechanicsSolver: default LargeStrainTotLag with Hencky strain."""
    if mechanicsSolver is None:
        mechanicsSolver = offbeat.mechanics_solver.LargeStrainTotLag(
            cylindricalStress=True, strainTensor="Hencky")

    # Updated solvers solve for the incremental displacement DD
    updated = isinstance(
        mechanicsSolver,
        (offbeat.mechanics_solver.LargeStrainUpdLag,
         offbeat.mechanics_solver.SmallStrainIncrementalUpdated),
    )
    Displacement = (
        fields.IncrementalDisplacement if updated else fields.Displacement)

    # %% 1) Mesh: regionCoupled bufferOuter/ipycInner pair
    sphere_mesh = mesh.sphere_1d(
        wedge_angle=wedge_angle, scale=um,
        inner_radius=0.0,
        layers=layers,
        gaps=[("Buffer", "bufferOuter", "ipycInner")],
    )

    # %% 2) Fields and BCs
    T = fields.Temperature(
        internalField=T0,
        boundaryField=dict(
            bufferOuter=bc.TrisoGap(value=T0, roughness=1e-6, jumpDistance=0.0),
            ipycInner=bc.TrisoGap(value=T0, roughness=1e-6, jumpDistance=0.0),
            outer=bc.FixedValue(value=T0),
        )
    )

    D = Displacement(
        internalField=[0, 0, 0],
        boundaryField=dict(
            # Gas fills the open buffer pores: no gas load on the buffer
            bufferOuter=bc.Contact(
                value=[0, 0, 0], penaltyFactor=0.1, relaxInterfacePressure=0.1),
            ipycInner=bc.GapContact(
                value=[0, 0, 0], penaltyFactor=0.1, relaxInterfacePressure=0.1),
            outer=bc.TractionDisplacement(
                value=[0, 0, 0], traction=Vector(0, 0, 0), pressure=p_outer),
        )
    )

    gap_gas = fields.GapGas(gasPressure=p_gas0)

    # Concentrations: zero at the outer surface, flux and value continuous
    # across the gap (no transfer resistance)
    N = [
        fields.Field(
            name=f"N_{s}", dimensions=fields.Dimension(moles=1, length=-3),
            internalField=0.0,
            boundaryField=dict(
                bufferOuter=bc.ConcentrationCoupled(value=0.0),
                ipycInner=bc.ConcentrationCoupled(value=0.0),
                outer=bc.FixedValue(value=0.0),
            ))
        for s in fission_products
    ]

    # %% 3) Materials
    kernel = materials.UO2(
        name="Kernel", Tref=Tref,
        enrichment=0.167, rGrain=5e-6,
        densityFraction=0.9863, theoreticalDensity=10960.0,
        emissivity=mat_props.emissivity.Constant(value=0.8),
        thermalExpansion=mat_props.thermal_expansion.Constant(
            value=10e-6, Tref=Tref),
    )
    kernel.isotopes = {
        "U": ActinideDict(
            ratioOverMetal=1.0,
            massNumbers=[235, 238],
            weightFractions=[0.167, 1 - 0.167],
        )
    }

    buffer = materials.Buffer(
        name="Buffer", Tref=Tref,
        density=rho_buffer, theoreticalDensity=rhoTD_buffer,
        emissivity=1.0,
        swelling=behaviour.swelling.BufferParfume(),
        constitutiveLaw=laws.MisesPlasticCreep(
            yieldStress=laws.yield_stress.Constant(sigmaY=1e60),
            creep=laws.creep.BufferParfume(),
        ),
    )

    def pyc(name):
        return materials.PyC(
            name=name, Tref=Tref,
            density=rho_pyc, conductivity=4.0, emissivity=1.0,
            swelling=behaviour.swelling.PyCParfume(asFabricatedAnisotropy=BAF_pyc),
            constitutiveLaw=laws.MisesPlasticCreep(
                yieldStress=laws.yield_stress.Constant(sigmaY=1e60),
                creep=laws.creep.PyCParfume(),
            ),
        )

    sic = materials.SiC(name="SiC", Tref=Tref)

    # %% 4) Case and physics
    case = OffbeatCase(mesh=sphere_mesh, caseFolder=caseFolder)

    case.thermalSolver   = offbeat.thermal_solver.SolidConduction()
    case.mechanicsSolver = mechanicsSolver
    case.rheology        = offbeat.rheology.Standard(thermalExpansion=True)
    case.burnup          = offbeat.burnup.FromPower()

    case.heatSource = offbeat.heat_source.TimeDependentVhgr(
        timePoints=vhgr_time, vhgr=vhgr, materials=["Kernel"])

    case.fastFlux = offbeat.fast_flux.TimeDependentAxialProfile(
        timePoints=[0.0, 1e9],
        fastFlux=[fast_flux, fast_flux],
        materials=[name for (name, _, _) in layers],
    )

    # Buffer pores = buffer volume - buffer mass/theoretical density
    case.gapGasModel = offbeat.gap_gas.TRISO(
        gapPatches=["bufferOuter", "ipycInner"],
        gapVolumeOffset=0.0,
        gasReserveVolume=0.0,
        gasReserveTemperature=T0,
        equationOfState="RedlichKwong",
        COProductionModel="Proksch",
        # Fission fragment range in UO2 (order of magnitude, 6-10 um)
        recoilRange=8e-6,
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
            igrain_boundary_vacancy_diffusion_coefficient=1,
            igrain_boundary_behaviour=1,
            igrain_boundary_micro_cracking=1,
            igrain_recrystallization=0,
            ifuel_reactor_type=0,
            igas_effective_coefficient=1,
            igas_sweeping=1,
        )
    )

    case.elementTransportSolver = et.FpDiffusion(
        fissionProducts=fission_products,
        diffusion={
            "Kernel":    dm.UO2Arrhenius(),
            "Buffer":    dm.SingleArrhenius(d1=1e-8, q1=0.0),
            "IPyC|OPyC": dm.PyCArrhenius(),
            "SiC":       dm.SiCArrhenius(),
        },
        yield_={
            "Kernel": {
                "Cs": ym.EnrichmentDependent(yieldLEU=0.14, yieldHEU=0.16),
                "Ag": ym.BurnupDependent(yieldCoeff=1.31625e-3, burnupExponent=0.55734),
                "Kr": ym.Constant(yield_=0.297),
            },
        },
    )

    case.materials = [kernel, buffer, pyc("IPyC"), sic, pyc("OPyC")]
    case.fields = [T, gap_gas, D] + N

    # %% 5) Settings
    case.solver.stressAnalysis.D = [1e-9, 1, 1e-9]
    case.solver.stressAnalysis.absErrD = 1e-12

    case.settings.endTime       = endTime
    case.settings.deltaT        = 1.0
    case.settings.writeControl  = "runTime"
    case.settings.writeInterval = 2.5e6

    case.settings.adjustableTimeStep        = True
    case.settings.minDeltaT                 = 1.0
    case.settings.maxDeltaT                 = 2e5
    case.settings.maxRelativeDeltaTIncrease = 1e9
    case.settings.minRelativeDeltaTDecrease = 1e9
    case.settings.maxRelativePowerIncrease  = 1e9
    case.settings.maxRelativePowerDecrease  = 1e9
    case.settings.maxBurnupIncrease         = 0.1
    case.settings.maxAverageCreep           = 1e-4
    case.settings.maxMaximumCreep           = 1e-4
    case.settings.maxFGR                    = 1e-8

    # Harmonic face diffusivity across the layer interfaces
    case.solver.fvSchemes.laplacianSchemes["laplacianFp"] = "Gauss harmonic corrected"

    # %% 6) Function objects
    r_out = layers[-1][1]*um
    case.functions = [
        functions.Graph(
            name="radialProfile",
            start=[0.0, 0.0, 0.0], end=[r_out, 0.0, 0.0],
            graph_type="midPoint",
            fields=["T", "sigma", "D"], nPoints=200, axis="x",
            writeControl="timeStep",
            interpolationScheme="cellPointFace",
        ),
        functions.PatchProbes(
            name="gapProbes",
            fields=["T", "D", "gapWidth", "interfaceP"],
            probeLocations=[[layers[1][1]*um, 0.0, 0.0]],
            patches=["bufferOuter", "ipycInner"],
            enabled=True,
        ),
        functions.FpRelease(name="fpRelease"),
        functions.WeibullFailure(name="weibullFailure", layers=weibull_layers),
    ]

    return case, sphere_mesh


if __name__ == "__main__":
    build_case()
