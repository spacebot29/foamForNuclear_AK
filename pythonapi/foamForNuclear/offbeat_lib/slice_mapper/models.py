from __future__ import annotations

from foamForNuclear._attrs_tools import offbeat_define
from typing import ClassVar
from foamForNuclear.common import OffbeatDict

@offbeat_define
class SliceMapper(OffbeatDict):
    TYPE: ClassVar[str] = "none"


@offbeat_define
class ByMaterial(SliceMapper):
    TYPE: ClassVar[str] = "byMaterial"


@offbeat_define
class AutoAxialSlices(SliceMapper):
    TYPE: ClassVar[str] = "autoAxialSlices"
    precision: float = 1e-6


@offbeat_define
class ByPellet(SliceMapper):
    TYPE: ClassVar[str] = "byPellet"