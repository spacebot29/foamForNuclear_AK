from foamForNuclear.offbeat_lib import OffbeatDict
from foamForNuclear._attrs_tools import offbeat_define, _to_List_float, _to_List_str
from typing import ClassVar
from foamForNuclear.common import List, Table
from attrs import field


@offbeat_define
class Swelling(OffbeatDict):
    TYPE: ClassVar[str] = "none"


@offbeat_define
class ConstantRate(Swelling):
    TYPE: ClassVar[str] = "constantRate"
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
class UPuO2Fbr(Swelling):
    TYPE: ClassVar[str] = "UPuO2Fbr"
    burnupName: str = "Bu"
    gapWidthName: str = "gapWidth"
    outerPatch: str
    par1: float | int = 0.020
    par2: float | int = 0.012
    par3: float | int = 0.0065


@offbeat_define
class UO2Frapcon(Swelling):
    TYPE: ClassVar[str] = "UO2Frapcon"
    burnupName: str = "Bu"
    densityName: str = "rho"
    par1: float | int = 6000
    par2: float | int = 80000
    par3: float | int = 2.974e+10
    par4: float | int = 2.315e-23
    par5: float | int = 86.4
    par6: float | int = 3.211e-23


@offbeat_define
class FeCrAl(Swelling):
    TYPE: ClassVar[str] = "FeCrAl"
    fastFluenceName: str = "fastFluence"
    par1: float | int = 4.5E-29


@offbeat_define
class Steel1515TiAim1(Swelling):
    TYPE: ClassVar[str] = "Steel1515TiAIM1"
    fastFluenceName: str = "fastFluence"
    par1: float | int = 1.3e-5
    par2: float | int = -2.5
    par3: float | int = 490
    par4: float | int = 100
    par5: float | int = 3.9


@offbeat_define
class ZircaloyBison(Swelling):
    TYPE: ClassVar[str] = "ZircaloyBison"
    fastFluenceName: str = "fastFluence"
    cladType: str = "ESCORE"


@offbeat_define
class Steel1515TiGeneralized(Swelling):
    TYPE: ClassVar[str] = "Steel1515TiGeneralized"
    fastFluenceName: str = "fastFluence"
    par1: float | int = 1.5e-3
    par2: float | int = -2.5
    par3: float | int = 450
    par4: float | int = 100
    par5: float | int = 2.75


@offbeat_define
class ZircaloyMatpro(Swelling):
    TYPE: ClassVar[str] = "ZircaloyMatpro"
    fastFluenceName: str = "fastFluence"
    coldWork: float | int = 0.0
    A: float | int = 1.407e-16
    par1: float | int = 240.8
    fz: float | int = 0.05


@offbeat_define
class UO2Matpro(Swelling):
    TYPE: ClassVar[str] = "UO2Matpro"
    burnupName: str = "Bu"
    densityName: str = "rho"
    par1: float | int = 5.577e-5
    par2: float | int = 1.96e-31
    par3: float | int = 2800
    par4: float | int = 11.73
    par5: float | int = -0.0162
    par6: float | int = -0.0178


@offbeat_define
class BufferParfume(Swelling):
    TYPE: ClassVar[str] = "BufferParfume"
    fastFluenceName: str = "fastFluence"
    fastFluxName: str = "fastFlux"
    densityName: str = "rho"
    fluxConversionFactor: float | int = 1.0
    
    
@offbeat_define
class PyCParfume(Swelling):
    TYPE: ClassVar[str] = "PyCParfume"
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