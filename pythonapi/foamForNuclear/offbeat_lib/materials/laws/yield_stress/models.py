from foamForNuclear.common import FoamForNuclearDict
from foamForNuclear._attrs_tools import ffn_define, _to_List_float
from typing import ClassVar
from foamForNuclear.common import Table, List
from attrs import field


@ffn_define
class YieldStress(FoamForNuclearDict):
    TYPE: ClassVar[str] = "none"


@ffn_define
class Hardening(YieldStress):
    TYPE: ClassVar[str] = "hardening"
    variable: str = "epsilonPEq"
    yieldStressTable: Table | None = None
    plasticStrainVsYieldStress: Table | None = None


@ffn_define
class Constant(YieldStress):
    TYPE: ClassVar[str] = "constant"
    sigmaY: float | int


@ffn_define
class FRAPTRAN(YieldStress):
    TYPE: ClassVar[str] = "Fraptran"
    CW: float | int
    fastFluenceName: str = "fastFluence"


@ffn_define
class UO2Scanair(YieldStress):
    TYPE: ClassVar[str] = "UO2Scanair"
    softeningTemperature: float | int = 2003.15
    residualYieldStress: float | int = 1e6
    transitionWidth: float | int = 20.0
