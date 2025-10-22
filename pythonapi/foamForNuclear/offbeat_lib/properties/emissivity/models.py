from foamForNuclear.offbeat_lib import OffbeatDict
from foamForNuclear._attrs_tools import offbeat_define
from typing import ClassVar


@offbeat_define
class Emissivity(OffbeatDict):
    TYPE: ClassVar[str] = "none"


@offbeat_define
class Constant(Emissivity):
    TYPE: ClassVar[str] = "constant"
    emissivity: float | int


@offbeat_define
class MoConstant(Emissivity):
    TYPE: ClassVar[str] = "MoConstant"


@offbeat_define
class ZyConstant(Emissivity):
    TYPE: ClassVar[str] = "ZyConstant"


@offbeat_define
class UO2RELAP(Emissivity):
    TYPE: ClassVar[str] = "UO2RELAP"
    par1: float | int = 0.7856
    par2: float | int = 1.5263e-5