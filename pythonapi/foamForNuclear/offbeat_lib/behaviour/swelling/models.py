from foamForNuclear.offbeat_lib import OffbeatDict
from foamForNuclear._attrs_tools import offbeat_define, _to_List_float, _to_List_str
from typing import ClassVar
from foamForNuclear.common import List, Table
from attrs import field


@offbeat_define
class Swelling(OffbeatDict):
    TYPE: ClassVar[str] = "none"


@offbeat_define
class Constant(Swelling):
    TYPE: ClassVar[str] = "constant"
    swellingRate: float | int
    fastFluenceName: str = "fastFluence"


@offbeat_define
class PyCCorrelation(Swelling):
    TYPE: ClassVar[str] = "PyCCorrelation"
    fastFluenceName: str = "fastFluence"
    sphereCoordinate: bool = True
    fluxConversionFactor: float | int = 1.0
    radialCoefficients: list | List = field(factory=list, converter=_to_List_float)
    tangentialCoefficients: list | List = field(factory=list, converter=_to_List_float)


@offbeat_define
class FBRMOX(Swelling):
    TYPE: ClassVar[str] = "FBRMOX"
    burnupName: str = "Bu"
    gapWidthName: str = "gapWidth"
    outerPatch: str
    par1: float | int = 0.020
    par2: float | int = 0.012
    par3: float | int = 0.0065


@offbeat_define
class UO2FRAPCON(Swelling):
    TYPE: ClassVar[str] = "UO2FRAPCON"
    burnupName: str = "Bu"
    densityName: str = "rho"
    outerPatch: str
    par1: float | int = 6000
    par2: float | int = 80000
    par3: float | int = 2.974e+10
    par4: float | int = 2.315e-23
    par5: float | int = 86.4
    par6: float | int = 3.211e-23


@offbeat_define
class FrCrAl(Swelling):
    TYPE: ClassVar[str] = "FrCrAl"
    fastFluenceName: str = "fastFluence"
    par1: float | int = 4.5E-29


@offbeat_define
class Steel1515TiAIM1(Swelling):
    TYPE: ClassVar[str] = "steel1515TiAIM1"
    fastFluenceName: str = "fastFluence"
    par1: float | int = 1.3e-5
    par2: float | int = -2.5
    par3: float | int = 490
    par4: float | int = 100
    par5: float | int = 3.9


@offbeat_define
class ZyBISON(Swelling):
    TYPE: ClassVar[str] = "ZyBISON"
    fastFluenceName: str = "fastFluence"
    cladType: str = "ESCORE"


@offbeat_define
class Steel1515TiGeneralized(Swelling):
    TYPE: ClassVar[str] = "steel1515TiGeneralized"
    fastFluenceName: str = "fastFluence"
    par1: float | int = 1.5e-3
    par2: float | int = -2.5
    par3: float | int = 450
    par4: float | int = 100
    par5: float | int = 2.75


@offbeat_define
class ZyMATPRO(Swelling):
    TYPE: ClassVar[str] = "ZyMATPRO"
    fastFluenceName: str = "fastFluence"
    coldWork: float | int = 0.0
    A: float | int = 1.407e-16
    par1: float | int = 240.8
    fz: float | int = 0.05


@offbeat_define
class UO2MATPRO(Swelling):
    TYPE: ClassVar[str] = "UO2MATPRO"
    burnupName: str = "Bu"
    densityName: str = "rho"
    par1: float | int = 5.577e-5
    par2: float | int = 1.96e-31
    par3: float | int = 2800
    par4: float | int = 11.73
    par5: float | int = -0.0162
    par6: float | int = -0.0178


@offbeat_define
class BufferPARFUME(Swelling):
    TYPE: ClassVar[str] = "BufferPARFUME"
    fastFluenceName: str = "fastFluence"
    fastFluxName: str = "fastFlux"
    densityName: str = "rho"
    fluxConversionFactor: float | int = 1.0
    
    
@offbeat_define
class PyCPARFUME(Swelling):
    TYPE: ClassVar[str] = "PyCPARFUME"
    fastFluenceName: str = "fastFluence"
    fastFluxName: str = "fastFlux"
    densityName: str = "rho"
    asFabricatedAnisotropy: float | int = 1.0
    fluxConversionFactor: float | int = 1.0
    sphereCoordinate: bool = True
    
    
@offbeat_define
class HastelloyNWrightSham(Swelling):
    TYPE: ClassVar[str] = "HastelloyNWrightSham"
    fastFluenceName: str = "fastFluence"
    par1: float | int = 9.845e-1
    par2: float | int = 4.385e-1
    par3: float | int = -9.81e-1
    par4: float | int = 490
    
    




@offbeat_define
class UO2MATPRO(Swelling):
    TYPE: ClassVar[str] = "UO2MATPRO"
    GdContent: float | int = 0.0
    densityFraction: float | int
    burnupName: str = "Bu"
    par1: float | int = 0.0452
    par2: float | int = 0.000246
    par3: float | int = 0.00187
    par4: float | int = 1.1599
    par5: float | int = 0.9
    par6: float | int = 0.04
    par7: float | int = 0.038
    par8: float | int = 0.28
    par9: float | int = 396.0
    par10: float | int = 6380.0
    par11: float | int = 3.5e9
    par12: float | int = 2.0 
    par13: float | int = 16360.0


@offbeat_define
class Mo(Swelling):
    TYPE: ClassVar[str] = "Mo"
    par1: float | int = 9.128E-06
    par2: float | int = 4.945E-2
    par3: float | int = 152


@offbeat_define
class UO2NFIR(Swelling):
    TYPE: ClassVar[str] = "UO2NFIR"
    GdContent: float | int = 0.0
    densityFraction: float | int
    burnupName: str = "Bu"


@offbeat_define
class BufferPARFUME(Swelling):
    TYPE: ClassVar[str] = "BufferPARFUME"
    densityName: str = "rho"
    initialDensity: float | int = 1000.0
    theoreticalDensity: float | int = 2250.0
    initialSwelling: float | int = 0.5
    theoreticalSwelling: float | int = 4.0


@offbeat_define
class SiCPARFUME(Swelling):
    TYPE: ClassVar[str] = "SiCPARFUME"
    par1: float | int = 17885.0
    par2: float | int = 2.0


@offbeat_define
class ZyRELAP(Swelling):
    TYPE: ClassVar[str] = "ZyRELAP"
    par1: float | int = 7.51
    par2: float | int = 2.09e-2
    par3: float | int = 1.45e-5
    par4: float | int = 7.67e-9


@offbeat_define
class SwindemanHastelloyN(Swelling):
    TYPE: ClassVar[str] = "SwindemanHastelloyN"
    par1: float | int = 8.431
    par2: float | int = 0.0205


@offbeat_define
class Steel1515TiTobbe(Swelling):
    TYPE: ClassVar[str] = "steel1515TiTobbe"
    par1: float | int = 13.95
    par2: float | int = 1.163e-2


@offbeat_define
class UO2IFA601(Swelling):
    TYPE: ClassVar[str] = "SwellingUO2IFA601"
    burnupName: str = "Bu"
    par1: float | int = 40
    par2: float | int = 5
    par3: float | int = 0.24
    par4: float | int = 0.457
    par5: float | int = 0.00433
    par6: float | int = 0.11
    par7: float | int = 0.0000132
    par8: float | int = 0.00188


@offbeat_define
class UPuO2Brancheria(Swelling):
    TYPE: ClassVar[str] = "UPuO2Brancheria"
    densityFraction: float | int


@offbeat_define
class UPuO2Kato(Swelling):
    TYPE: ClassVar[str] = "UPuO2Kato"
    densityFraction: float | int


@offbeat_define
class UPuO2LanningBeyer(Swelling):
    TYPE: ClassVar[str] = "UPuO2LanningBeyer"
    densityFraction: float | int
    burnupName: str = "Bu"


@offbeat_define
class UPuO2MagniMAMOX(Swelling):
    TYPE: ClassVar[str] = "UPuO2MagniMAMOX"
    burnupName: str = "Bu"
    kappaInf: float | int = 1.755
    phi: float | int = 128.75e3
    A0: float | int = 0.01926
    Ax: float | int = 1.06e-6
    APu: float | int = 2.63e-8
    B0: float | int = 2.39e-4
    BPu: float | int = 1.37e-13
    D: float | int = 5.27e9
    E: float | int = 17109.5


@offbeat_define
class UPuO2Philipponeau(Swelling):
    TYPE: ClassVar[str] = "UPuO2Philipponeau"
    burnupName: str = "Bu"
    B: float | int = 2.885e-4
    C: float | int = 76.38e-12