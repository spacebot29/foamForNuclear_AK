# AUTO-GENERATED FILE. DO NOT EDIT BY HAND.
# Generated from OFFBEAT/OpenFOAM YAML docs + C++ TypeName/inheritance.

from __future__ import annotations
from typing import Any, ClassVar
from attrs import field
from foamForNuclear._attrs_tools import offbeat_define
from foamForNuclear.common import OffbeatDict

@offbeat_define
class ThermalSubSolver(OffbeatDict):
    """
    Options
    -------
    heatFluxSummary : bool
        Activates the calculation of the heat flowing out from every surface of the
        domain and prints this information to the terminal.
        (default: False; required: False)

    calculateEnthalpy : bool
        Activates the calculation of the enthalpy deposited in the fuel materials
        (useful for RIA cases).
        (default: False; required: False)
    """
    TYPE: ClassVar[str] = 'constant'
    heatFluxSummary: bool = False
    calculateEnthalpy: bool = False

Constant = ThermalSubSolver  # alias

@offbeat_define
class ReadTemperature(Constant):
    """
    Options (inherited)
    -------------------
    heatFluxSummary : bool
        Activates the calculation of the heat flowing out from every surface of the
        domain and prints this information to the terminal.
        (default: False; required: False)

    calculateEnthalpy : bool
        Activates the calculation of the enthalpy deposited in the fuel materials
        (useful for RIA cases).
        (default: False; required: False)
    """
    TYPE: ClassVar[str] = 'readTemperature'

@offbeat_define
class SolidConduction(Constant):
    """
    Options (inherited)
    -------------------
    heatFluxSummary : bool
        Activates the calculation of the heat flowing out from every surface of the
        domain and prints this information to the terminal.
        (default: False; required: False)

    calculateEnthalpy : bool
        Activates the calculation of the enthalpy deposited in the fuel materials
        (useful for RIA cases).
        (default: False; required: False)
    """
    TYPE: ClassVar[str] = 'solidConduction'
