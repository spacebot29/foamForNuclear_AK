from foamForNuclear.offbeat_lib import OffbeatDict
from foamForNuclear._attrs_tools import offbeat_define, _to_List_str, _is_number_when_flag
from typing import ClassVar, Optional
from attrs import field
from foamForNuclear.common import List


@offbeat_define
class Relocation(OffbeatDict):
    TYPE: ClassVar[str] = "none"


@offbeat_define
class UO2FRAPCON(Relocation):
    TYPE: ClassVar[str] = "UO2FRAPCON"
    burnupName: str = "Bu"
    heatSourceName: str = "Q"
    gapWidthName: str = "gapWidth"
    recoveryFraction: float | int = 0.0
    relaxRecovery: float | int = 1.0
    GapCold: float | int
    DiamCold: float | int
    outerPatch: str
    modifiedRelocationModel: bool = True