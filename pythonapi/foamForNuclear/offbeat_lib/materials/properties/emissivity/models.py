from foamForNuclear.offbeat_lib import OffbeatDict
from foamForNuclear._attrs_tools import offbeat_define
from typing import ClassVar


@offbeat_define
class Emissivity(OffbeatDict):
    TYPE: ClassVar[str] = "none"


@offbeat_define
class Constant(Emissivity):
    TYPE: ClassVar[str] = "constant"
    value: float | int


@offbeat_define
class MolybdenumConstant(Emissivity):
    TYPE: ClassVar[str] = "MolybdenumConstant"


@offbeat_define
class ZircaloyConstant(Emissivity):
    TYPE: ClassVar[str] = "ZircaloyConstant"


@offbeat_define
class UO2Relap(Emissivity):
    TYPE: ClassVar[str] = "UO2Relap"
    par1: float | int = 0.7856
    par2: float | int = 1.5263e-5