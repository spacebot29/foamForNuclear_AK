from __future__ import annotations

import attrs

from foamForNuclear._attrs_tools import offbeat_define, _to_List_str
from typing import ClassVar
from foamForNuclear.common import OffbeatDict, OpenFOAMDict, List
from attrs import field, validators as v

from foamForNuclear.timeProfile import OffbeatTimeProfile

@offbeat_define
class GapGasModel(OffbeatDict):
    TYPE: ClassVar[str] = "none"


@offbeat_define
class Triso(GapGasModel):
    TYPE: ClassVar[str] = "TRISO"
    gapVolumeOffset: float | int = 0.0
    gasReserveVolume: float | int = 0.0
    gasReserveTemperature: float | int = 290.0
    gasReserveTemperatureList: OffbeatTimeProfile | None = None
    bufferZones: str = "Buffer"
    kernelZones: str = "Kernel"
    bufferOuterPatches: str = "bufferOuter"
    OuterPatch: str = "outer"
    bufferPorosity: float = 0.4
    COProductionModel: str = "Proksch"
    model3D: bool = False


@offbeat_define
class Frapcon(GapGasModel):
    TYPE: ClassVar[str] = "FRAPCON"
    gapVolumeOffset: float | int = 0.0
    gasReserveVolume: float | int = 0.0
    gasReserveTemperature: float | int = 290
    gasReserveTemperatureList: OffbeatTimeProfile | None = None
    gapPatches: list | List = field(factory=list, converter=_to_List_str)
    holePatches: list | List = field(factory=list, converter=_to_List_str)
    topFuelPatches: list | List = field(factory=list, converter=_to_List_str)
    bottomFuelPatches: list | List=field(factory=list, converter=_to_List_str)
    includeCentralHole: bool = True
