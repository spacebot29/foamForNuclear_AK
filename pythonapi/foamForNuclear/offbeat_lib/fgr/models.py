# AUTO-GENERATED FILE. DO NOT EDIT BY HAND.
# Generated from OFFBEAT/OpenFOAM YAML docs + C++ TypeName/inheritance.

from __future__ import annotations
from typing import Any, ClassVar
from attrs import field
from attrs import validators as attr_v
from foamForNuclear._attrs_tools import ffn_define
from foamForNuclear.common import FoamForNuclearDict

from foamForNuclear.common import SciantixDict

@ffn_define
class FissionGasRelease(FoamForNuclearDict):
    """
    Base fission gas release (FGR) model class. It disables fission gas production and
    release, and therefore also disables any FGR-related gaseous swelling.

    With this selection, **no additional fission-gas fields** (e.g. concentrations,
    release fractions) are created or evolved.
    """
    TYPE: ClassVar[str] = 'none'

@ffn_define
class SCIANTIX(FissionGasRelease):
    """
    Fission gas release (FGR) model that couples OFFBEAT with the 0-D
    SCIANTIX code developed at Politecnico di Milano.


    Options
    -------
    relax : scalar
        Relaxation factor applied to fission gas release and gaseous swelling
        quantities when coupling SCIANTIX with OFFBEAT.
        (default: 1; required: False)

    nFrequency : int
        Number of outer iterations to skip between successive SCIANTIX executions.
        Increasing this value reduces computational cost but may affect convergence.
        (default: 1; required: False)

    addToRegistry : bool
        If enabled, SCIANTIX variables are registered as volumetric OpenFOAM fields
        (e.g. `volScalarField`) and written to disk, allowing visualization and
        probing in ParaView.
        (default: False; required: False)

    refabricatedRod : bool
        If enabled, the FGR fraction is calculated relative to the gas inventory
        at the start of the transient rather than the total produced inventory.
        Use for refabricated rod simulations.
        (default: False; required: False)

    SCIANTIX : dictionary
        Sub-dictionary defining SCIANTIX input parameters.

        If present, this dictionary overrides the external `input_settings.txt`
        file. Parameters correspond directly to SCIANTIX model switches and
        numerical options (e.g. grain growth, diffusion models, bubble evolution,
        solver selection).
        (required: False)
    """
    TYPE: ClassVar[str] = 'SCIANTIX'
    relax: float | int = 1.0
    nFrequency: int = 1
    addToRegistry: bool = False
    refabricatedRod: bool = False
    SCIANTIX: SciantixDict = field(factory=SciantixDict)

# SCIANTIX 2.5 input (fgrSCIANTIX2): model switches are required, the models
# not verified in the coupling must be 0, scaling factors default to 1
@ffn_define
class Sciantix2Dict(FoamForNuclearDict):
    """
    SCIANTIX switches (int, required): iGrainGrowth, iFissionProductDiffusivity, iDiffusionSolver, iIntraGranularBubbleBehavior, iResolutionRate, iTrappingRate, iNucleationRate, iGrainBoundaryVacancyDiffusivity, iGrainBoundaryBehaviour, iGrainBoundaryMicroCracking, iGrainBoundaryVenting, iHelium, iHeDiffusivity, iGrainBoundarySweeping, iHeliumProductionRate, iBubbleDiffusivity, iReleaseMode.
    Not verified in the coupling (int, must be 0): iOutput, iFuelMatrix, iRadioactiveFissionGas, iHighBurnupStructureFormation, iHighBurnupStructurePorosity, iStoichiometryDeviation, iChromiumSolubility, iDensification, iThermochimica.
    Scaling factors (float, default 1): sf_resolution_rate, sf_trapping_rate, sf_nucleation_rate, sf_diffusivity, sf_temperature, sf_fission_rate, sf_diffusion_based_release, sf_helium_production_rate, sf_grain_boundary_energy, sf_fabricated_porosity, sf_cs_production.
    Initial_composition_U: U234, U235, U236, U237, U238 content (wt%), five values.
    See fgrSCIANTIX2.yaml.
    """
    iGrainGrowth: int = field(validator=attr_v.instance_of(int))
    iFissionProductDiffusivity: int = field(validator=attr_v.instance_of(int))
    iDiffusionSolver: int = field(validator=attr_v.instance_of(int))
    iIntraGranularBubbleBehavior: int = field(validator=attr_v.instance_of(int))
    iResolutionRate: int = field(validator=attr_v.instance_of(int))
    iTrappingRate: int = field(validator=attr_v.instance_of(int))
    iNucleationRate: int = field(validator=attr_v.instance_of(int))
    iGrainBoundaryVacancyDiffusivity: int = field(validator=attr_v.instance_of(int))
    iGrainBoundaryBehaviour: int = field(validator=attr_v.instance_of(int))
    iGrainBoundaryMicroCracking: int = field(validator=attr_v.instance_of(int))
    iGrainBoundaryVenting: int = field(validator=attr_v.instance_of(int))
    iHelium: int = field(validator=attr_v.instance_of(int))
    iHeDiffusivity: int = field(validator=attr_v.instance_of(int))
    iGrainBoundarySweeping: int = field(validator=attr_v.instance_of(int))
    iHeliumProductionRate: int = field(validator=attr_v.instance_of(int))
    iBubbleDiffusivity: int = field(validator=attr_v.instance_of(int))
    iReleaseMode: int = field(validator=attr_v.instance_of(int))
    Initial_composition_U: list[float | int]
    iOutput: int = field(default=0, validator=attr_v.in_([0]))
    iFuelMatrix: int = field(default=0, validator=attr_v.in_([0]))
    iRadioactiveFissionGas: int = field(default=0, validator=attr_v.in_([0]))
    iHighBurnupStructureFormation: int = field(default=0, validator=attr_v.in_([0]))
    iHighBurnupStructurePorosity: int = field(default=0, validator=attr_v.in_([0]))
    iStoichiometryDeviation: int = field(default=0, validator=attr_v.in_([0]))
    iChromiumSolubility: int = field(default=0, validator=attr_v.in_([0]))
    iDensification: int = field(default=0, validator=attr_v.in_([0]))
    iThermochimica: int = field(default=0, validator=attr_v.in_([0]))
    sf_resolution_rate: float | int = field(default=1.0, validator=attr_v.instance_of((float, int)))
    sf_trapping_rate: float | int = field(default=1.0, validator=attr_v.instance_of((float, int)))
    sf_nucleation_rate: float | int = field(default=1.0, validator=attr_v.instance_of((float, int)))
    sf_diffusivity: float | int = field(default=1.0, validator=attr_v.instance_of((float, int)))
    sf_temperature: float | int = field(default=1.0, validator=attr_v.instance_of((float, int)))
    sf_fission_rate: float | int = field(default=1.0, validator=attr_v.instance_of((float, int)))
    sf_diffusion_based_release: float | int = field(default=1.0, validator=attr_v.instance_of((float, int)))
    sf_helium_production_rate: float | int = field(default=1.0, validator=attr_v.instance_of((float, int)))
    sf_grain_boundary_energy: float | int = field(default=1.0, validator=attr_v.instance_of((float, int)))
    sf_fabricated_porosity: float | int = field(default=1.0, validator=attr_v.instance_of((float, int)))
    sf_cs_production: float | int = field(default=1.0, validator=attr_v.instance_of((float, int)))

@ffn_define
class SCIANTIX2(FissionGasRelease):
    """
    Fission gas release (FGR) model that couples OFFBEAT with SCIANTIX 2.5
    (pre-release), next to the SCIANTIX 1.4 coupling selected with `type SCIANTIX`.


    Options
    -------
    relax : scalar
        Relaxation factor of the released gas and the gaseous swelling between
        outer iterations.
        (default: 1; required: False)

    nFrequency : int
        SCIANTIX runs every `nFrequency` outer iterations.
        (default: 1; required: False)

    addToRegistry : bool
        Register the SCIANTIX state as volume fields, written in the time folders
        (for ParaView or probes). Otherwise it is written only in
        `uniform/SCIANTIX_Fields`.
        (default: False; required: False)

    refabricatedRod : bool
        FGR in % of the gas inventory at the start of the run instead of the total
        produced (refabricated rods restarted from a base irradiation).
        (default: False; required: False)

    SCIANTIX : dictionary
        SCIANTIX 2.5 model switches, scaling factors and initial composition
        (see Sciantix2Dict).
        (required: True)
    """
    TYPE: ClassVar[str] = 'SCIANTIX2'
    SCIANTIX: Sciantix2Dict
    relax: float | int = 1.0
    nFrequency: int = 1
    addToRegistry: bool = False
    refabricatedRod: bool = False

@ffn_define
class SCIANTIXRIA(FissionGasRelease):
    """
    Fission gas release (FGR) model that is intended for **RIA or
    transient simulations following a base irradiation phase**.

    The expected workflow is:
    1. Run the base irradiation using the `SCIANTIX` FGR model.
    2. Restart the simulation from a written time step.
    3. Switch the FGR model to `SCIANTIXRIA`.


    Options
    -------
    relax : scalar
        Relaxation factor applied to released gas fractions and associated
        swelling terms. Useful for improving numerical stability in strongly
        coupled transient simulations.
        (default: 1; required: False)

    addToRegistry : bool
        If enabled, SCIANTIX variables are registered as volumetric OpenFOAM fields
        and written to disk, allowing visualization and probing in ParaView.
        (default: False; required: False)

    releaseHBS : bool
        Activate fission gas release associated with High Burnup Structure (HBS)
        formation.

        When enabled, both burnup- and temperature-based thresholds are evaluated.
        (default: True; required: False)

    buReleaseThresholdHBS : scalar
        Burnup threshold for HBS-related gas release, expressed in MWd/t.
        (default: 80000; required: False)

    temperatureReleaseThresholdHBS : scalar
        Temperature threshold for HBS-related gas release, expressed in Kelvin.
        (default: 1000; required: False)

    damageReleaseThreshold : scalar
        Damage threshold triggering inter-granular gas release.
        The damage field is typically computed by the selected `damageModel`
        in the constitutive law.
        (default: 0.85; required: False)
    """
    TYPE: ClassVar[str] = 'SCIANTIXRIA'
    relax: float | int = 1.0
    addToRegistry: bool = False
    releaseHBS: bool = True
    buReleaseThresholdHBS: float | int = 80000.0
    temperatureReleaseThresholdHBS: float | int = 1000.0
    damageReleaseThreshold: float | int = 0.85
