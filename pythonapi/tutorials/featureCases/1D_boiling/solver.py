import foamForNuclear as ffn
from foamForNuclear.mesh import BlockMesh

def build_solver(thMesh: BlockMesh):
    #==============================================================================*
    # Physics
    #==============================================================================*

    #==============================================================================*
    # Solver
    thSolver = ffn.solvers.thermal_hydraulics.TwoPhaseThermalHydraulicsSolver(
        region="fluidRegion", removeBaffles=False, mesh=thMesh)

    thSolver.residualKd = 10

    thSolver.fluid1.fields()

    #==============================================================================*
    # Fluid properties (liquid)
    thSolver.fluid1 = ffn.solvers.thermal_hydraulics.Fluid(
        name = "liquid", 
        thermophysicalProperties = ffn.thermophysicalProperty.SodiumPolynomial(),
        stateOfMatter = "liquid",
        dispersedDiameterModel = ffn.porous_medium.dispersed_diameter.Constant(value=0.01))

    thSolver.fluid1.turbulenceProperties.simulationType = "laminar"

    #==========================================================================*
    # Fluid properties (vapour)
    thSolver.fluid2 = ffn.solvers.thermal_hydraulics.Fluid(
        name = "vapour", 
        thermophysicalProperties = ffn.thermophysicalProperty.SodiumVapourPerfectGas(),
        stateOfMatter = "gas",
        thermoResidualAlpha = 0.1,
        dispersedDiameterModel = ffn.porous_medium.dispersed_diameter.Constant(value=0.01))

    thSolver.fluid2.turbulenceProperties.simulationType = "laminar"


    # #==============================================================================*
    # Structure properties
    lowTopStruct = ffn.porous_medium.Structure(zones=["low", "top"], volumeFraction=0.5, Dh=0.01)

    midStruct = ffn.porous_medium.Structure(zones=['mid'], volumeFraction=0.5, Dh=0.005)
    midStruct.powerModel = ffn.porous_medium.power_models.FixedPower(
        volumetricArea=100,
        T=652.15,
        Cp=500,
        rho=7700,
        powerDensity=4.5e8,
    )

    thSolver.structures += [lowTopStruct, midStruct]

    # # # # Power Off Criterion TODO: add a power_off_criterion_models and heat_excangher models, same level as structures
    # # # phaseProperties.structureProperties.powerOffCriterionModel = ffn.porous_medium.TimerPowerOffCriterionModel(
    # # #     time=7
    # # # )

    #==============================================================================*
    # Regime maps
    regimeMap = ffn.porous_medium.regime_map.OneParameter(
        name="slugMist",
        parameter="normalized.alpha.vapour",
        regimeBounds=ffn.OpenFOAMDict({
            "slug": ffn.List([0, 0.85]),
            "mist": ffn.List([0.95, 1]),
        })
    )

    thSolver.regimeMapModels += [regimeMap]

    #==============================================================================*
    # Fluid-structure models
    thSolver.fluid1_structure.dragModels.append(
        ffn.porous_medium.drag.ReynoldsPower(coeff=2, exp=-0.125, zones=["low", "mid", "top"]))

    # Heat Transfer Models
    thSolver.fluid1_structure.heatTransferModels.append(
        ffn.porous_medium.heat_transfer.SuperpositionNucleateBoiling(
            zones=['mid'],
            forcedConvection=ffn.porous_medium.heat_transfer.NusseltReynoldsPrandtlPower(
                const=7.48467, coeff=0.02994, expRe=0.77, expPr=0.77
            ),
            poolBoiling=ffn.porous_medium.heat_transfer.Shah(useExplicitHeatFlux=False),
            flowEnhancementFactor=ffn.porous_medium.heat_transfer.enhancement.CobraTf(),
            suppressionFactor=ffn.porous_medium.heat_transfer.suppression.CobraTf()
        ))

    thSolver.fluid1_structure.pairGeometryModel = ffn.porous_medium.pair_geometry.PairGeometryModel(
        contactPartitionModel=ffn.porous_medium.pair_geometry.contact_partition.ByRegime(
            regimeMap="slugMist",
            regimes=[
                ffn.OpenFOAMDict(name="slug", items={"type": "constant", "value": 1.0}),
                ffn.OpenFOAMDict(name="mist", items={"type": "constant", "value": 0.1}),
            ]),
        )

    #==============================================================================*
    # Fluid-fluid models

    # Drag Models
    thSolver.fluid_fluid.dragModels.append(
        ffn.porous_medium.drag.SchillerNaumann())

    # Heat Transfer Models
    thSolver.fluid_fluid.heatTransferModels.append(
        ffn.porous_medium.heat_transfer.NusseltReynoldsPrandtlPower(const=10, coeff=0, expRe=0, expPr=0, phaseName="liquid"))

    thSolver.fluid_fluid.heatTransferModels.append(
        ffn.porous_medium.heat_transfer.NusseltReynoldsPrandtlPower(const=10, coeff=0, expRe=0, expPr=0, phaseName="vapour"))

    # Two Phase Drag Multiplier
    thSolver.fluid_fluid.twoPhaseDragMultiplierModel = ffn.porous_medium.two_phase_drag_multiplier.Kaiser88(multiplierFluid="liquid")

    # Pair Geometry Models
    thSolver.fluid_fluid.pairGeometryModel = ffn.porous_medium.pair_geometry.PairGeometryModel(
        dispersionModel=ffn.porous_medium.pair_geometry.dispersion.ByRegime(
            regimeMap="slugMist",
            regimes=[
                ffn.OpenFOAMDict(name="slug", items={"type": "constant", "dispersedPhase": "vapour"}),
                ffn.OpenFOAMDict(name="mist", items={"type": "constant", "dispersedPhase": "liquid"}),
            ]),
        interfacialAreaDensityModel=ffn.porous_medium.pair_geometry.interfacial_area_density.Spherical()
    )

    # Phase Change Model
    thSolver.fluid_fluid.phaseChangeModel = ffn.porous_medium.phase_change.HeatDriven(
        mode="conductionLimited",
        correctLatentHeat=False,
        latentHeatModel=ffn.porous_medium.phase_change.latent_heat.FinkLeibowitz(adjust=True),
        saturationModel=ffn.porous_medium.phase_change.saturation.BrowningPotter()
    )

    return thSolver