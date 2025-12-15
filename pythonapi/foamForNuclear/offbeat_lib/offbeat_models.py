from __future__ import annotations

import attrs as attr
from attrs import field, validators as v
from foamForNuclear._attrs_tools import offbeat_define, _to_List_float, _to_List_str, _is_number_when_flag
from foamForNuclear._attrs_tools import _to_List_tuple_float, _to_List_tuple2_float, _resolve_type, _to_Vector
from typing import ClassVar

import foamForNuclear
from foamForNuclear.common import *
import foamForNuclear.common
from foamForNuclear.timeProfile import OffbeatTimeProfile


# Interpolation types for ffn InterpolationTable
_INTERPOLATION_METHOD_TYPES = {"linear", "step"}

# Strain measures (Only for large strain solvers)
_STRAINS_TYPES = {"linear", "EulerAlmansi", "GreenLagrange", "Hencky"}

# just a tentative change before big changes
@offbeat_define
class AxialProfileOffbeat(OffbeatDict):
    TYPE: ClassVar[str] = "none"


@offbeat_define
class FlatAxialProfileOffbeat(AxialProfileOffbeat):
    TYPE: ClassVar[str] = "flat"


@offbeat_define
class TimeDependentTabulatedAxialProfileOffbeat(AxialProfileOffbeat):
    TYPE: ClassVar[str] = "timeDependentTabulated"
    timePoints: list | List = field(factory=list, converter=_to_List_float)
    axialLocations: list | List = field(factory=list, converter=_to_List_float)
    data: list | Table | None = None
    #to be improved the way we set default data, should be similar to timepoints
    axialInterpolationMethod: str = "linear"
    burnupInterpolationMethod: str = "linear"


@offbeat_define
class AzimuthalProfileOffbeat(OffbeatDict):
    TYPE: ClassVar[str] = "none"


@offbeat_define
class RadialProfileOffbeat(OffbeatDict):
    TYPE: ClassVar[str] = "none"


@offbeat_define
class FlatRadialProfileOffbeat(RadialProfileOffbeat):
    TYPE: ClassVar[str] = "flat"


@offbeat_define
class FromBurnupRadialProfileOffbeat(RadialProfileOffbeat):
    TYPE: ClassVar[str] = "fromBurnup"


#==============================================================================*

@offbeat_define
class ThermoMechanicsCouplingOptions(OffbeatDict):
    correctTFromTH: bool = False
    correctDispForNeutro: bool = False


@offbeat_define
class GlobalOptions(OffbeatDict):
    TYPE: ClassVar[str] = "global"
    pinDirection: foamForNuclear.common.Vector = field(
        default=foamForNuclear.common.Vector(0.0, 0.0, 1.0), converter=_to_Vector)
    reactorType: str = "LWR"
    angularFraction: float = 0.0
    linkedFuel: bool = False

#==============================================================================*
# Thermal solver

@offbeat_define
class ThermalSolver(OffbeatDict):
    TYPE: ClassVar[str] = "fromLatestTime"
    heatFluxSummary: bool = False
    calculateEnthalpy: bool = False
    averageFieldsForMappings: bool | None = None


@offbeat_define
class ReadTemperatureThermalSolver(ThermalSolver):
    TYPE: ClassVar[str] = "readTemperature"


@offbeat_define
class SolidConductionThermalSolver(ThermalSolver):
    TYPE: ClassVar[str] = "solidConduction"
    
#==============================================================================*
# Mechanical solver

@offbeat_define
class MechanicsSolver(OffbeatDict):
    TYPE: ClassVar[str] = "fromLatestTime"
    forceSummary: bool = False
    cylindricalStress: bool = False
    sphericalStress: bool = False
    RhieChowCorrection: bool = True
    multiMaterialCorrection: OpenFOAMDict = field(
        default=attr.Factory(lambda self: OpenFOAMDict({"type": "uniform","defaultWeights": 1}), takes_self=True)) 


@offbeat_define
class SmallStrainMechanicsSolver(MechanicsSolver):
    TYPE: ClassVar[str] = "smallStrain"


@offbeat_define
class SmallStrainIncrementalUpdatedMechanicsSolver(MechanicsSolver):
    TYPE: ClassVar[str] = "smallStrainIncrementalUpdated"
    updateMesh: bool = True


@offbeat_define
class LargeStrainTotLagMechanicsSolver(MechanicsSolver):
    TYPE: ClassVar[str] = "largeStrainTotLag"
    strainTensor: str = field(
        default="EulerAlmansi", validator=v.and_(v.instance_of(str), v.in_(_STRAINS_TYPES)))


@offbeat_define
class LargeStrainUpdLagMechanicsSolver(MechanicsSolver):
    TYPE: ClassVar[str] = "largeStrainUpdLag"
    strainTensor: str = field(
        default="EulerAlmansi", validator=v.and_(v.instance_of(str), v.in_(_STRAINS_TYPES)))


#==============================================================================*
# Neutronics solver

@offbeat_define
class NeutronicsSolver(OffbeatDict):
    TYPE: ClassVar[str] = "fromLatestTime"


@offbeat_define
class DiffusionNeutronicsSolver(NeutronicsSolver):
    TYPE: ClassVar[str] = "diffusion"


#==============================================================================*
# Element transport solver

@offbeat_define
class ElementTransportSolver(OffbeatDict):
    TYPE: ClassVar[str] = "fromLatestTime"


@offbeat_define
class ByListElementTransportSolver(ElementTransportSolver):
    TYPE: ClassVar[str] = "byList"
    solvers: list | List = field(factory=list, converter=_to_List_str)


#==============================================================================*
# Burnup

@offbeat_define
class Burnup(OffbeatDict):
    TYPE: ClassVar[str] = "none"
    

@offbeat_define
class ConstantBurnup(Burnup):
    TYPE: ClassVar[str] = "constant"


@offbeat_define
class FromPowerBurnup(Burnup):
    TYPE: ClassVar[str] = "fromPower"
    heatSourceName: str = "Q"


@offbeat_define
class LassmannBurnup(Burnup):
    TYPE: ClassVar[str] = "Lassmann"
    convergencePrecision: float = 1e-2


#==============================================================================*
# Fission Gas Release

@offbeat_define
class FissionGasRelease(OffbeatDict):
    TYPE: ClassVar[str] = "none"


# A helper class to define Sciantix input settings
# Default corresponds to classic LWR settings
@offbeat_define
class SciantixDict(OffbeatDict):
        iverification: int                                   = 0 #(0= no verification)
        igrain_growth: int                                   = 1 #(1 = ainscough)
        iinert_gas_behavior: int                             = 1 #(1= do IGB)
        igas_diffusion_coefficient: int                      = 1 #(1= Turnbull et al., 1988)
        iintra_bubble_evolution: int                         = 1 #(1=Pizzocri et al., 2018)
        ibubble_radius: int                                  = 1 #(1= Olander&Wongy, 2006)
        iresolution_rate: int                                = 1 #(1=Turnbull 1971)
        itrapping_rate: int                                  = 1 #(1= Ham 1958)
        inucleation_rate: int                                = 1 #(1= Baker 1971)
        isolver: int                                         = 1 #(1= SDA, Pizzocri et al., 2019)
        iformat_output: int                                  = 1 #(1 = output.txt, values separated by tabs)
        igrain_boundary_vacancy_diffusion_coefficient: int   = 1 #(1= Reynolds and Burton, 1979)
        igrain_boundary_behaviour: int                       = 1 #(1= do InterGranularGasBehavior - Pastore et al., 2013; Barani et al., 2017)
        igrain_boundary_micro_cracking: int                  = 1 #(1 = Barani et al., 2017)
        igrain_recrystallization: int                        = 0 #(0 = non active)
        ifuel_reactor_type: int                              = 0 #(0=UO2/PWR)
        igas_effective_coefficient: int                      = 1 #gas effective (=0) or single atom (=1)
        igas_sweeping: int                                   = 1 #add boundary gas sweeping
        imicro_cracking_span: int                            = 0    
        sf_resolution_rate: int                              = 1
        sf_trapping_rate: int                                = 1
        sf_nucleation_rate: int                              = 1
        sf_diffusion_rate: int                               = 1

@offbeat_define
class SciantixFissionGasRelease(FissionGasRelease):
    TYPE: ClassVar[str] = "SCIANTIX"
    nFrequency: int = 1
    relax: float | int = 1.0
    addToRegistry: bool = False
    refabricatedRod: bool = False
    SCIANTIX: SciantixDict = field(factory=SciantixDict)


#==============================================================================*
# Gap Gas

@offbeat_define
class GapGasModel(OffbeatDict):
    TYPE: ClassVar[str] = "none"


@offbeat_define
class TrisoGapGasModel(GapGasModel):
    TYPE: ClassVar[str] = "TRISO"
    gapVolumeOffset: float | int = 0.0
    gasReserveVolume: float | int = 0.0
    gasReserveTemperature: float | int = 290.0
    gasReserveTemperatureList: OffbeatTimeProfile | None = None
    bufferZones: str = "Buffer"
    kernelZones: str = "Kernel"
    bufferOuterPatches: str = "bufferOuter"
    OuterPatch: str = "outer"
    bufferPorosity: float = 0.4
    COProductionModel: str = "Proksch"
    model3D: bool = False


@offbeat_define
class FrapconGapGasModel(GapGasModel):
    TYPE: ClassVar[str] = "FRAPCON"
    gapVolumeOffset: float | int = 0.0
    gasReserveVolume: float | int = 0.0
    gasReserveTemperature: float | int = 290
    gasReserveTemperatureList: OffbeatTimeProfile | None = None
    gapPatches: list | List = field(factory=list, converter=_to_List_str)
    holePatches: list | List = field(factory=list, converter=_to_List_str)
    topFuelPatches: list | List = field(factory=list, converter=_to_List_str)
    bottomFuelPatches: list | List=field(factory=list, converter=_to_List_str)
    includeCentralHole: bool = True


#==============================================================================*
# Rheology

@offbeat_define
class Rheology(OffbeatDict):
    TYPE: ClassVar[str] = "NOT IMPLEMENTED"


@offbeat_define
class ByMaterialRheology(Rheology):
    TYPE: ClassVar[str] = "byMaterial"
    thermalExpansion: bool = True
    planeStress: bool = False
    modifiedPlaneStrain: bool = False
    springModulus: float | int = 3500.0
    coolantPressureList: OffbeatTimeProfile | Table | None = None    

#==============================================================================*
# Stress Analysis

@offbeat_define
class StressAnalysis(OffbeatDict):
    """
    StressAnalysis object

    Parameters
    ----------
    nCorrectors : int
    maxOuterIter : int
    referencePairs : List | list | np.ndarray
    D : Vector
    T : float
    relD : float
    relT : float
    """
    
    nCorrectors: int | OpenFOAMDict = 20
    maxOuterIter: int = 100
    referencePairs: list | List = field(factory=list, converter=_to_List_tuple2_float)
    D: list | List = field(default=attr.Factory(lambda self: List([1e-5, 1e-5, 1e-5]), takes_self=True), converter=_to_List_float)
    T: float = 1e-5
    neutronFlux0: float = 1e-5
    useRelResD: bool = False
    useRelResT: bool = False
    useRelResNeutronFlux0: bool = False
    relD: float | None = field(default=None, validator=_is_number_when_flag("useRelResD"))
    relT: float | None = field(default=None, validator=_is_number_when_flag("useRelResT"))
    relneutronFlux0: float | None = field(default=None, validator=_is_number_when_flag("useRelResNeutronFlux0"))
    absErrD: float | int | None = None
    absErrT: float | int | None = None


#==============================================================================*
# Heat Source

@offbeat_define
class HeatSource(OffbeatDict):
    """
    Base class for heat source options.

    """
    TYPE: ClassVar[str] = "none"


@offbeat_define
class TimeDependentLhgrHeatSource(HeatSource):
    TYPE: ClassVar[str] = "timeDependentLhgr"
    materials: list | List = field(factory=list, converter=_to_List_str)
    timePoints: list | List = field(factory=list, converter=_to_List_float)
    lhgr: list | List       = field(factory=list, converter=_to_List_float)    
    timeInterpolationMethod: str = field(
        default="linear", validator=v.and_(v.instance_of(str), v.in_(_INTERPOLATION_METHOD_TYPES)))
    axialProfile: AxialProfileOffbeat | None = None
    azimuthalProfile: AzimuthalProfileOffbeat | None = None
    radialProfile: RadialProfileOffbeat | None = None
    externalPowerUpdate: bool | None = None


@offbeat_define
class TimeDependentVhgrHeatSource(HeatSource):
    TYPE: ClassVar[str] = "timeDependentVhgr"
    materials: list | List = field(factory=list, converter=_to_List_str)
    timePoints: list | List = field(factory=list, converter=_to_List_float)
    vgr: list | List       = field(factory=list, converter=_to_List_float)  
    timeInterpolationMethod: str = field(
        default="linear", validator=v.and_(v.instance_of(str), v.in_(_INTERPOLATION_METHOD_TYPES)))
    axialProfile: AxialProfileOffbeat | None = None
    azimuthalProfile: AzimuthalProfileOffbeat | None = None
    radialProfile: RadialProfileOffbeat | None = None
    externalPowerUpdate: bool | None = None


#==============================================================================*
# Fast Flux

@offbeat_define
class FastFlux(OffbeatDict):
    """
    Base class for fast flux options.

    """
    TYPE: ClassVar[str] = "none"
       

@offbeat_define
class TimeDependentFastFlux(FastFlux):
    TYPE: ClassVar[str] = "timeDependentLhgr"
    materials: list | List = field(factory=list, converter=_to_List_str)
    timePoints: list | List = field(factory=list, converter=_to_List_float)
    fastFlux: list | List       = field(factory=list, converter=_to_List_float)    
    timeInterpolationMethod: str = field(
        default="linear", validator=v.and_(v.instance_of(str), v.in_(_INTERPOLATION_METHOD_TYPES)))
    axialProfile: AxialProfileOffbeat | None = None
    radialProfile: RadialProfileOffbeat | None = None


#==============================================================================*
# Corrosion

@offbeat_define
class Corrosion(OffbeatDict):
    TYPE: ClassVar[str] = "constant"


# TODO: must be improved to allow  per-dict IDE suggestions
@offbeat_define
class ByPatchCorrosion(Corrosion):
    TYPE: ClassVar[str] = "byPatch"
    patches: OpenFOAMDict = field(factory=OpenFOAMDict)


#==============================================================================*
# Slice mapper

@offbeat_define
class SliceMapper(OffbeatDict):
    TYPE: ClassVar[str] = "none"


@offbeat_define
class ByMaterialSliceMapper(SliceMapper):
    TYPE: ClassVar[str] = "byMaterial"


@offbeat_define
class AutoAxialSliceMapper(SliceMapper):
    TYPE: ClassVar[str] = "autoAxialSlices"
    precision: float = 1e-6


@offbeat_define
class ByPelletSliceMapper(SliceMapper):
    TYPE: ClassVar[str] = "byPellet"
