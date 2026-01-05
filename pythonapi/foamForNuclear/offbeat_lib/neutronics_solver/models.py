# AUTO-GENERATED FILE. DO NOT EDIT BY HAND.
# Generated from OFFBEAT/OpenFOAM YAML docs + C++ TypeName/inheritance.

from __future__ import annotations
from typing import Any, ClassVar
from attrs import field
from foamForNuclear._attrs_tools import offbeat_define
from foamForNuclear.common import OffbeatDict

@offbeat_define
class NeutronicsSubSolver(OffbeatDict):
    TYPE: ClassVar[str] = 'none'

@offbeat_define
class Diffusion(NeutronicsSubSolver):
    TYPE: ClassVar[str] = 'diffusion'
