from __future__ import annotations

from foamForNuclear._attrs_tools import offbeat_define
from typing import ClassVar
from foamForNuclear.common import OffbeatDict

@offbeat_define
class Burnup(OffbeatDict):
    TYPE: ClassVar[str] = "none"
    

@offbeat_define
class Constant(Burnup):
    TYPE: ClassVar[str] = "constant"


@offbeat_define
class FromPower(Burnup):
    TYPE: ClassVar[str] = "fromPower"
    heatSourceName: str = "Q"


@offbeat_define
class Lassmann(Burnup):
    TYPE: ClassVar[str] = "Lassmann"
    convergencePrecision: float = 1e-2