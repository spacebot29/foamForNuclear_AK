from foamForNuclear.common import OffbeatDict
from foamForNuclear._attrs_tools import offbeat_define
from typing import ClassVar


@offbeat_define
class Damage(OffbeatDict):
    TYPE: ClassVar[str] = "none"
    
@offbeat_define
class IsotropicCracking(Damage):
    TYPE: ClassVar[str] = "isotropicCracking"
    isotropicCrackingType: str = "Barani"
    nCracksMax: int = 12
    
@offbeat_define
class Mazars(Damage):
    TYPE: ClassVar[str] = "mazars"
    damageMax: float | int = 0.99
    temperatureFragmentationThreshold: float | int = 1500
    equivalentStrainRateThreshold: bool = False
    strainRateThreshold: float | int = 0.1
    excludeAxialCmpt: bool = False
    relaxDamage: float | int = 1.0