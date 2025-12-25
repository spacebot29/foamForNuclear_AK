from __future__ import annotations

from foamForNuclear._attrs_tools import offbeat_define, _to_List_float, _to_List_str
from typing import ClassVar
from foamForNuclear.common import OffbeatDict, List
from attrs import field, validators as v

from ..profiles import axial_profile, radial_profile

# Interpolation types for ffn InterpolationTable
_INTERPOLATION_METHOD_TYPES = {"linear", "step"}

@offbeat_define
class HeatSource(OffbeatDict):
    """
    Base class for heat source options.

    """
    TYPE: ClassVar[str] = "none"


@offbeat_define
class TimeDependentLhgr(HeatSource):
    TYPE: ClassVar[str] = "timeDependentLhgr"
    materials: list | List = field(factory=list, converter=_to_List_str)
    timePoints: list | List = field(factory=list, converter=_to_List_float)
    lhgr: list | List       = field(factory=list, converter=_to_List_float)    
    timeInterpolationMethod: str = field(
        default="linear", validator=v.and_(v.instance_of(str), v.in_(_INTERPOLATION_METHOD_TYPES)))
    axialProfile: axial_profile.AxialProfile = field(factory=axial_profile.Flat)
    # azimuthalProfile: AzimuthalProfile | None = None
    radialProfile: radial_profile.RadialProfile = field(factory=radial_profile.Flat)
    externalPowerUpdate: bool | None = None


@offbeat_define
class TimeDependentVhgr(HeatSource):
    TYPE: ClassVar[str] = "timeDependentVhgr"
    materials: list | List = field(factory=list, converter=_to_List_str)
    timePoints: list | List = field(factory=list, converter=_to_List_float)
    vgr: list | List       = field(factory=list, converter=_to_List_float)  
    timeInterpolationMethod: str = field(
        default="linear", validator=v.and_(v.instance_of(str), v.in_(_INTERPOLATION_METHOD_TYPES)))
    axialProfile: axial_profile.AxialProfile = field(factory=axial_profile.Flat)
    # azimuthalProfile: AzimuthalProfile | None = None
    radialProfile: radial_profile.RadialProfile = field(factory=radial_profile.Flat)
    externalPowerUpdate: bool | None = None