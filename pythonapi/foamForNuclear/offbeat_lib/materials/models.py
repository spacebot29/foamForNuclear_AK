from __future__ import annotations
from typing import Optional

from foamForNuclear.offbeat_lib import OffbeatDict
from foamForNuclear._attrs_tools import offbeat_define, _to_List_float
from typing import ClassVar
from attrs import field, Factory
from foamForNuclear.common import OpenFOAMListDict, Table, List

from . import properties
from .behaviour import swelling, relocation, densification, failure


@offbeat_define
class Material(OffbeatDict):
    TYPE: ClassVar[str] = "none"
    density: properties.density.Density | None = None
    conductivity: properties.conductivity.Conductivity | None = None 
    heatCapacity: properties.heat_capacity.HeatCapacity | None = None 
    emissivity: properties.emissivity.Emissivity | None = None 
    YoungModulus: properties.young_modulus.YoungModulus | None = None 
    PoissonRatio: properties.poisson_ratio.PoissonRatio | None = None 
    thermalExpansion: properties.thermal_expansion.ThermalExpansion | None = None 


@offbeat_define
class Constant(Material):
    TYPE: ClassVar[str] = "constant"    

    @classmethod
    def preset(
        cls,
        *,
        name: str, 
        rho: float | int = 1000, k: float | int = 20, cp: float | int =200, emissivity: float | int = 0.8,
        E: float | int = 100e9, nu: float | int = 0.3, alpha: float | int = 1e-5, Tref: float | int = 293
    ) -> Constant:
        return cls(
            name=name,
            density=properties.density.Constant(value=rho),
            conductivity=properties.conductivity.Constant(value=k),
            heatCapacity=properties.heat_capacity.Constant(value=cp),
            emissivity=properties.emissivity.Constant(value=emissivity),
            YoungModulus=properties.young_modulus.Constant(value=E),
            PoissonRatio=properties.poisson_ratio.Constant(value=nu),
            thermalExpansion=properties.thermal_expansion.Constant(value=alpha, Tref=Tref)
        )


# @offbeat_define
# class Buffer(Material):
#     TYPE: ClassVar[str] = "buffer"
#     swelling: swelling.Swelling | None 

    # theoreticalDensity: float | int = 2250.0
       
#     @classmethod
#     def preset(
#         cls,
#         *,
#         name: str, 
#         initialDensity: float | int = 1000, theoreticalDensity: float | int = 2250, 
#         initialConductivity: float | int = 0.5, theoreticalConductivity: float | int = 4, 
#         cp: float | int =720, emissivity: float | int = 0.0,
#         nu: float | int = 0.33, Tref: float | int = 293
#     ) -> Constant:
#         return cls(
#             name=name,
#             density=properties.density.Constant(rho=initialDensity),
#             conductivity=properties.conductivity.BufferParfume(
#                 initialDensity=initialDensity, theoreticalDensity=theoreticalDensity, 
#                 initialConductivity=initialConductivity, theoreticalConductivity=theoreticalConductivity
#             ),
#             heatCapacity=properties.heat_capacity.Constant(cp=cp),
#             emissivity=properties.emissivity.Constant(emissivity=emissivity),
#             YoungModulus=properties.young_modulus.BufferParfume(),
#             PoissonRatio=properties.poisson_ratio.Constant(nu=nu),
#             thermalExpansion=properties.thermal_expansion.BufferParfume(Tref=Tref),
#             swelling=swelling.BufferParfume()
#         )


# @offbeat_define
# class Hastelloy(Material):
#     TYPE: ClassVar[str] = "hastelloy"    
#     # density: properties.density.Density = field(factory=properties.density.Constant)
#     # conductivity: properties.conductivity.Conductivity = field(factory=properties.conductivity.HastelloyNSwindeman)
#     # heatCapacity: properties.heat_capacity.HeatCapacity = field(factory=properties.heat_capacity.Constant)
#     # emissivity: properties.emissivity.Emissivity = field(factory=properties.emissivity.Constant)
#     # YoungModulus: properties.young_modulus.YoungModulus = field(factory=properties.young_modulus.WatrousHastelloyN)
#     # PoissonRatio: properties.poisson_ratio.PoissonRatio = field(factory=properties.poisson_ratio.Constant)
#     # thermalExpansion: properties.thermal_expansion.ThermalExpansion = field(factory=properties.thermal_expansion.HastelloyNSwindeman)
#     # swelling: swelling.Swelling = field(factory=swelling.HastelloyNWrightSham)


# @offbeat_define
# class Inconel600(Material):
#     TYPE: ClassVar[str] = "inconel600"    
#     density: properties.density.Density = field(factory=properties.density.Constant)


# @offbeat_define
# class Molybdenum(Material):
#     TYPE: ClassVar[str] = "molybdenum"    
#     # density: properties.density.Density = field(factory=properties.density.MoConstant)
#     # conductivity: properties.conductivity.Conductivity = field(factory=properties.conductivity.Molybdenum)
#     # heatCapacity: properties.heat_capacity.HeatCapacity = field(factory=properties.heat_capacity.Molybdenum)
#     # emissivity: properties.emissivity.Emissivity = field(factory=properties.emissivity.MoConstant)
#     # YoungModulus: properties.young_modulus.YoungModulus = field(factory=properties.young_modulus.Molybdenum)
#     # PoissonRatio: properties.poisson_ratio.PoissonRatio = field(factory=properties.poisson_ratio.MoConstant)
#     # thermalExpansion: properties.thermal_expansion.ThermalExpansion = field(factory=properties.thermal_expansion.Molybdenum)
#     # swelling: swelling.Swelling = field(factory=swelling.FeCrAl)


# @offbeat_define
# class PyC(Material):
#     TYPE: ClassVar[str] = "PyC"    
#     # density: properties.density.Density = field(factory=properties.density.Constant)
#     # conductivity: properties.conductivity.Conductivity = field(factory=properties.conductivity.Constant)
#     # heatCapacity: properties.heat_capacity.HeatCapacity = field(factory=properties.heat_capacity.Constant)
#     # emissivity: properties.emissivity.Emissivity = field(factory=properties.emissivity.Emissivity)
#     # YoungModulus: properties.young_modulus.YoungModulus = field(factory=properties.young_modulus.PyCParfume)
#     # PoissonRatio: properties.poisson_ratio.PoissonRatio = field(factory=properties.poisson_ratio.Constant)
#     # thermalExpansion: properties.thermal_expansion.ThermalExpansion = field(factory=properties.thermal_expansion.PyCParfume)
#     # swelling: swelling.Swelling = field(factory=swelling.PyCParfume)


# @offbeat_define
# class SiC(Material):
#     TYPE: ClassVar[str] = "SiC"    
#     # density: properties.density.Density = field(factory=properties.density.Constant)
#     # conductivity: properties.conductivity.Conductivity = field(factory=properties.conductivity.SiCParfume)
#     # heatCapacity: properties.heat_capacity.HeatCapacity = field(factory=properties.heat_capacity.SiCSnead)
#     # emissivity: properties.emissivity.Emissivity = field(factory=properties.emissivity.Emissivity)
#     # YoungModulus: properties.young_modulus.YoungModulus = field(factory=properties.young_modulus.SiCParfume)
#     # PoissonRatio: properties.poisson_ratio.PoissonRatio = field(factory=properties.poisson_ratio.Constant)
#     # thermalExpansion: properties.thermal_expansion.ThermalExpansion = field(factory=properties.thermal_expansion.SiCParfume)


# @offbeat_define
# class Steel1515Ti(Material):
#     TYPE: ClassVar[str] = "Steel1515Ti"    
#     # density: properties.density.Density = field(factory=properties.density.Steel1515TiSchumann)
#     # conductivity: properties.conductivity.Conductivity = field(factory=properties.conductivity.Steel1515TiTobbe)
#     # heatCapacity: properties.heat_capacity.HeatCapacity = field(factory=properties.heat_capacity.Steel1515TiBanerjee)
#     # emissivity: properties.emissivity.Emissivity = field(factory=properties.emissivity.ZircaloyConstant)
#     # YoungModulus: properties.young_modulus.YoungModulus = field(factory=properties.young_modulus.Steel1515TiTobbe)
#     # PoissonRatio: properties.poisson_ratio.PoissonRatio = field(factory=properties.poisson_ratio.Steel1515TiTobbe)
#     # thermalExpansion: properties.thermal_expansion.ThermalExpansion = field(factory=properties.thermal_expansion.Steel1515TiGehr)
#     # swelling: swelling.Swelling = field(factory=swelling.Steel1515TiGeneralized)


@offbeat_define
class IsotopesDict(OffbeatDict):
    ratioOverMetal: float | int = 1.0
    massNumbers: list | List = field(factory=list, converter=_to_List_float)
    weightFractions: list | List = field(factory=list, converter=_to_List_float)


@offbeat_define
class FuelMaterial(Material):
    TYPE: ClassVar[str] = "fuelMaterial"
    densityFraction: float | int = 0.95
    theoreticalDensity: float | int = 10960.0
    GdContent: float | int = 0.0
    oxygenMetalRatio: float | int = 2.0
    rGrain: float | int = 10e-6
    dishFraction: float | int = 0.0
    isotopes: OpenFOAMListDict | None = None


@offbeat_define
class UO2(FuelMaterial):
    TYPE: ClassVar[str] = "UO2"
    densification: densification.Densification | None = None 
    swelling: swelling.Swelling | None = None 
    relocation: relocation.Relocation | None = None 
    failure: failure.Failure | None = None 
    # # # pore_velocity: pore_velocity.PoreVelocity | None = None
       
    @classmethod
    def preset_lwr(
        cls,
        *,
        name: str,
        # shared
        enrichment: float = 0.03,
        oxygenMetalRatio: float = 2.0,
        densityFraction: float = 0.95,
        theoreticalDensity: float = 10960.0,
        GdContent: float = 0.0,
        rGrain: float = 10e-6,
        Tref: float = 293.0,
        dishFraction: float = 0.0,
        # densification
        resinteringDensityChange: float = 0.1,
        Tsintering: float = 1800.0,
        # relocation knobs
        recoveryFraction: float = 0.0,
        relaxRecovery: float = 1.0,
        GapCold: float = 8e-5,
        DiamCold: float = 9e-3,
        outerPatch: str = "fuelOuter",
        modifiedRelocationModel: bool = True,
    ) -> UO2:
        """
        Build a ready-to-run UO2 with sane defaults.
        Tweak submodels after construction if needed (e.g., u.densification.resinteringDensityChange = 0.3).
        """

        UDict = IsotopesDict(name="U", ratioOverMetal=1.0, massNumbers=[235, 238],
                             weightFractions=[enrichment, 1-enrichment])

        return cls(
            name=name,
            # Material properties
            density=properties.density.UO2Constant(
                theoreticalDensity=theoreticalDensity,
            ),
            conductivity=properties.conductivity.UO2Matpro(),
            heatCapacity=properties.heat_capacity.UO2Matpro(),
            emissivity=properties.emissivity.UO2Relap(),
            YoungModulus=properties.young_modulus.UO2Matpro(),
            PoissonRatio=properties.poisson_ratio.UO2Constant(),
            thermalExpansion=properties.thermal_expansion.UO2Relap(Tref=Tref),
            # Base properties
            densityFraction=densityFraction,
            theoreticalDensity=theoreticalDensity,
            GdContent=GdContent,
            oxygenMetalRatio=oxygenMetalRatio,
            rGrain=rGrain,
            dishFraction=dishFraction,
            # Composition            
            isotopes=OpenFOAMListDict(IsotopesDict, "isotopes",[UDict]),
            densification=densification.UO2Frapcon(
                resinteringDensityChange=resinteringDensityChange,
                Tsintering=Tsintering,
            ),
            # Behavioral models
            swelling=swelling.UO2Frapcon(),
            relocation=relocation.UO2Frapcon(
                recoveryFraction=recoveryFraction,
                relaxRecovery=relaxRecovery,
                GapCold=GapCold,
                DiamCold=DiamCold,
                outerPatch=outerPatch,
                modifiedRelocationModel=modifiedRelocationModel,
            ),
            failure=failure.Failure(),
        ) 


# @offbeat_define
# class UPuO2(Material):
#     TYPE: ClassVar[str] = "UPuO2"    

    # densityFraction: float | int = 0.945
    # theoreticalDensity: float | int = 10430.0 
#     # density: properties.density.Density = field(factory=properties.density.UPuO2Constant)
#     # conductivity: properties.conductivity.Conductivity = field(factory=properties.conductivity.MaUPuO2Magni)
#     # heatCapacity: properties.heat_capacity.HeatCapacity = field(factory=properties.heat_capacity.UPuO2Matpro)
#     # emissivity: properties.emissivity.Emissivity = field(factory=properties.emissivity.UO2Relap)
#     # YoungModulus: properties.young_modulus.YoungModulus = field(factory=properties.young_modulus.UPuO2Matpro)
#     # PoissonRatio: properties.poisson_ratio.PoissonRatio = field(factory=properties.poisson_ratio.UPuO2Constant)
#     # thermalExpansion: properties.thermal_expansion.ThermalExpansion = field(factory=properties.thermal_expansion.UPuO2Matpro)
#     # densification: densification.Densification = field(factory=densification.UO2Frapcon)
#     # swelling: swelling.Swelling = field(factory=swelling.UO2Frapcon)
#     # relocation: relocation.Relocation = field(factory=relocation.UO2Frapcon)
#     # failure: failure.Failure = field(factory=failure.Failure)
#     # # pore_velocity: pore_velocity.PoreVelocity = field(factory=pore_velocity.PoreVelocity)
#     # isotopes: OpenFOAMListDict = field(default=Factory(lambda self: 
#     #     OpenFOAMListDict(IsotopesDict, "isotopes",), takes_self=True))


# @offbeat_define
# class Zircaloy(Material):
#     TYPE: ClassVar[str] = "zircaloy"    
#     # density: properties.density.Density = field(factory=properties.density.ZircaloyIAEA)
#     # conductivity: properties.conductivity.Conductivity = field(factory=properties.conductivity.ZircaloyRelap)
#     # heatCapacity: properties.heat_capacity.HeatCapacity = field(factory=properties.heat_capacity.ZircaloyIAEA)
#     # emissivity: properties.emissivity.Emissivity = field(factory=properties.emissivity.ZircaloyConstant)
#     # YoungModulus: properties.young_modulus.YoungModulus = field(factory=properties.young_modulus.ZircaloyMatpro)
#     # PoissonRatio: properties.poisson_ratio.PoissonRatio = field(factory=properties.poisson_ratio.ZircaloyConstant)
#     # thermalExpansion: properties.thermal_expansion.ThermalExpansion = field(factory=properties.thermal_expansion.ZircaloyMatpro)
#     # densification: densification.Densification = field(factory=densification.UO2Frapcon)
#     # swelling: swelling.Swelling = field(factory=swelling.ZircaloyBISON)
#     # # phase_transition: phase_transition.PhaseTransition = field(factory=phase_transition.ZircaloyDynamic)
#     # failure: failure.Failure = field(factory=failure.Failure)
#     # # pore_velocity: pore_velocity.PoreVelocity = field(factory=pore_velocity.PoreVelocity)