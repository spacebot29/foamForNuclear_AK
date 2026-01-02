from __future__ import annotations

from foamForNuclear._attrs_tools import offbeat_define, _to_List_str, _to_List_float
from typing import ClassVar
from foamForNuclear.common import OffbeatDict, List
from attrs import field, validators as v

from ..profiles import axial_profile, radial_profile

# Interpolation types for ffn InterpolationTable
_INTERPOLATION_METHOD_TYPES = {"linear", "step"}

@offbeat_define
class FastFlux(OffbeatDict):
    """
    Base class for fast flux options.

    """
    TYPE: ClassVar[str] = "none"
       

@offbeat_define
class TimeDependentAxialProfile(FastFlux):
    TYPE: ClassVar[str] = "timeDependentAxialProfile"
    materials: list | List = field(factory=list, converter=_to_List_str)
    timePoints: list | List = field(factory=list, converter=_to_List_float)
    fastFlux: list | List       = field(factory=list, converter=_to_List_float)    
    timeInterpolationMethod: str = field(
        default="linear", validator=v.and_(v.instance_of(str), v.in_(_INTERPOLATION_METHOD_TYPES)))
    axialProfile: axial_profile.AxialProfile = field(factory=axial_profile.Flat)
    radialProfile: radial_profile.RadialProfile = field(factory=radial_profile.Flat)