from __future__ import annotations

from foamForNuclear._attrs_tools import offbeat_define
from typing import ClassVar
from foamForNuclear.common import OffbeatDict

@offbeat_define
class ThermalSolver(OffbeatDict):
    TYPE: ClassVar[str] = "fromLatestTime"
    heatFluxSummary: bool = False
    calculateEnthalpy: bool = False
    averageFieldsForMappings: bool | None = None


@offbeat_define
class ReadTemperature(ThermalSolver):
    TYPE: ClassVar[str] = "readTemperature"


@offbeat_define
class SolidConduction(ThermalSolver):
    TYPE: ClassVar[str] = "solidConduction"