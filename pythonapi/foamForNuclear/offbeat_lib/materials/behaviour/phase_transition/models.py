from foamForNuclear.offbeat_lib import OffbeatDict
from foamForNuclear._attrs_tools import offbeat_define, _to_List_str, _is_number_when_flag
from typing import ClassVar, Optional
from attrs import field
from foamForNuclear.common import List


@offbeat_define
class PhaseTransition(OffbeatDict):
    TYPE: ClassVar[str] = "none"


@offbeat_define
class ZircaloyDynamic(PhaseTransition):
    TYPE: ClassVar[str] = "ZircaloyDynamic"