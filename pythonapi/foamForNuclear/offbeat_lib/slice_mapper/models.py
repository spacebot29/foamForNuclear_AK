# AUTO-GENERATED FILE. DO NOT EDIT BY HAND.
# Generated from OFFBEAT/OpenFOAM YAML docs + C++ TypeName/inheritance.

from __future__ import annotations
from typing import Any, ClassVar
from attrs import field
from foamForNuclear._attrs_tools import offbeat_define
from foamForNuclear.common import OffbeatDict

@offbeat_define
class SliceMapper(OffbeatDict):
    TYPE: ClassVar[str] = 'none'

@offbeat_define
class AutoAxialSlices(SliceMapper):
    """
    Options
    -------
    precision : scalar
        Precision used to group cell-center axial coordinates when building slices.
        The axial coordinate is rounded to multiples of `precision`.
        (default: 1e-06; required: False)
    """
    TYPE: ClassVar[str] = 'autoAxialSlices'
    precision: float | int = 1e-06

@offbeat_define
class ByMaterial(SliceMapper):
    TYPE: ClassVar[str] = 'byMaterial'

@offbeat_define
class ByPellets(SliceMapper):
    TYPE: ClassVar[str] = 'byPellets'
