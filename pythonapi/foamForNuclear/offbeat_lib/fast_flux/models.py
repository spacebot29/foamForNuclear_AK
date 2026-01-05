# AUTO-GENERATED FILE. DO NOT EDIT BY HAND.
# Generated from OFFBEAT/OpenFOAM YAML docs + C++ TypeName/inheritance.

from __future__ import annotations
from typing import Any, ClassVar
from attrs import field
from foamForNuclear._attrs_tools import offbeat_define
from foamForNuclear.common import OffbeatDict

from ..profiles import axial_profile

@offbeat_define
class FastFlux(OffbeatDict):
    TYPE: ClassVar[str] = 'none'

@offbeat_define
class Constant(FastFlux):
    TYPE: ClassVar[str] = 'constant'

@offbeat_define
class TimeDependentAxialProfile(Constant):
    """
    Options
    -------
    timePoints : list[scalar]
        List of time points at which the rod-average fast flux values are provided.
        The time unit depends on the `userTime` setting (seconds by default).
        (required: True)

    fastFlux : list[scalar]
        List of rod-average fast flux values (n/cm²/s), one per entry in
        `timePoints`.
        (required: True)

    timeInterpolationMethod : word
        Time interpolation method used between entries in `timePoints`.
        Typical options are `linear` or `step`.
        (default: 'linear'; required: False)

    materials : list[word]
        List of materials or cellZones where the fast flux model is applied.
        If omitted, the model is applied everywhere.
        (required: False)

    axialProfile : axialProfile
        Sub-dictionary defining the axial profile model.

        The profile may be time-independent (e.g. `flat`) or time-dependent
        (e.g. `timeDependentTabulated`). Refer to the `axialProfile` class documentation
        for available models and required parameters.
        (required: True)
    """
    TYPE: ClassVar[str] = 'timeDependentAxialProfile'
    timePoints: list[float | int]
    fastFlux: list[float | int]
    timeInterpolationMethod: str = 'linear'
    materials: list[str] | None = None
    axialProfile: axial_profile.AxialProfile = field(factory=axial_profile.Flat)
