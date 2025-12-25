from __future__ import annotations

from foamForNuclear._attrs_tools import offbeat_define
from typing import ClassVar
from foamForNuclear.common import OffbeatDict

@offbeat_define
class NeutronicsSolver(OffbeatDict):
    TYPE: ClassVar[str] = "fromLatestTime"

@offbeat_define
class Diffusion(NeutronicsSolver):
    TYPE: ClassVar[str] = "diffusion"