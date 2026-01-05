# AUTO-GENERATED FILE. DO NOT EDIT BY HAND.
# Generated from OFFBEAT/OpenFOAM YAML docs + C++ TypeName/inheritance.

from __future__ import annotations
from typing import Any, ClassVar
from attrs import field
from foamForNuclear._attrs_tools import offbeat_define
from foamForNuclear.common import OffbeatDict

from ..profiles import axial_profile
from ..profiles import radial_profile

@offbeat_define
class HeatSource(OffbeatDict):
    TYPE: ClassVar[str] = 'none'

@offbeat_define
class Constant(HeatSource):
    TYPE: ClassVar[str] = 'constant'

@offbeat_define
class ConstantLhgr(Constant):
    """
    Options
    -------
    lhgr : scalar
        The constant linear heat generation rate in W/m.
        (required: True)

    materials : list[word]
        A list of material (or cellZones names) where the heat source model applies.
        (required: True)

    axialProfile : axialProfile
        A sub-dictionary that specifies the type of axial profile.
        (required: True)

    radialProfile : radialProfile
        A sub-dictionary that specifies the type of radial profile.
        (required: True)

    useReferenceDimensions : bool
        Activate reading reference dimensions for axial profile (`zMin` and `zMax`) from the
        dictionary.
        (default: False; required: False)

    zMin : scalar
        Reference axial coordinate of the bottom of the fuel region (only if
        `useReferenceDimensions` is true).
        (required: False)

    zMax : scalar
        Reference axial coordinate of the top of the fuel region (only if
        `useReferenceDimensions` is true).
        (required: False)

    volumeFraction : scalar
        Fraction of the reference rod present in the local mesh (only if
        `useReferenceDimensions` is true).
        (required: False)
    """
    TYPE: ClassVar[str] = 'constantLhgr'
    lhgr: float | int
    materials: list[str]
    axialProfile: axial_profile.AxialProfile = field(factory=axial_profile.Flat)
    radialProfile: radial_profile.RadialProfile = field(factory=radial_profile.Flat)
    useReferenceDimensions: bool = False
    zMin: float | int | None = None
    zMax: float | int | None = None
    volumeFraction: float | int | None = None

@offbeat_define
class LaserHeatSource(Constant):
    """
    Options
    -------
    alphaAbsorption : scalar
        The absorption coefficient of the material in $m^{-1}$.
        (required: True)

    beamDirection : vector
        A vector that specifies the direction of the laser beam.
        (required: True)

    useEffectiveAlpha : bool
        Whether to use the effective absorption coefficient.
        (required: True)

    materials : list[word]
        A list of material (or cellZones names) where the heat source model applies.
        (required: True)
    """
    TYPE: ClassVar[str] = 'laserHeatSource'
    alphaAbsorption: float | int
    beamDirection: list[int | float]
    useEffectiveAlpha: bool
    materials: list[str]

@offbeat_define
class TimeDependentVhgr(Constant):
    """
    Options
    -------
    timePoints : list[scalar]
        A list of time values at which the lhgr is provided. The time unit depends
        on the userTime selected by the user (seconds by default).
        (required: True)

    lhgr : list[scalar]
        A list of lhgr values in W/m, one value per time-point.
        (required: True)

    timeInterpolationMethod : word
        Select the time interpolation method for time steps that fall in between the time
        points in `timePoints`.
        (default: 'linear'; required: True)

    materials : list[word]
        A list of material (or cellZones names) where the heat source model applies.
        (required: True)

    axialProfile : axialProfile
        A sub-dictionary that specifies the type of axial profile.
        (required: True)

    radialProfile : radialProfile
        A sub-dictionary that specifies the type of radial profile.
        (required: True)

    useReferenceDimensions : bool
        Activate reading reference dimensions for axial profile (`zMin` and `zMax`) from the
        dictionary.
        (default: False; required: False)

    zMin : scalar
        Reference axial coordinate of the bottom of the fuel region (only if
        `useReferenceDimensions` is true).
        (required: False)

    zMax : scalar
        Reference axial coordinate of the top of the fuel region (only if
        `useReferenceDimensions` is true).
        (required: False)

    volumeFraction : scalar
        Fraction of the reference rod present in the local mesh (only if
        `useReferenceDimensions` is true).
        (required: False)
    """
    TYPE: ClassVar[str] = 'timeDependentVhgr'
    timePoints: list[float | int]
    lhgr: list[float | int]
    timeInterpolationMethod: str = 'linear'
    materials: list[str]
    axialProfile: axial_profile.AxialProfile = field(factory=axial_profile.Flat)
    radialProfile: radial_profile.RadialProfile = field(factory=radial_profile.Flat)
    useReferenceDimensions: bool = False
    zMin: float | int | None = None
    zMax: float | int | None = None
    volumeFraction: float | int | None = None

@offbeat_define
class TimeDependentLhgr(ConstantLhgr):
    """
    Options
    -------
    timePoints : list[scalar]
        A list of time values at which the lhgr is provided. The time unit depends
        on the userTime selected by the user (seconds by default).
        (required: True)

    lhgr : list[scalar]
        A list of lhgr values in W/m, one value per time-point.
        (required: True)

    timeInterpolationMethod : word
        Select the time interpolation method for time steps that fall in between the time
        points in `timePoints`.
        (default: 'linear'; required: True)

    materials : list[word]
        A list of material (or cellZones names) where the heat source model applies.
        (required: True)

    axialProfile : axialProfile
        A sub-dictionary that specifies the type of axial profile.
        (required: True)

    radialProfile : radialProfile
        A sub-dictionary that specifies the type of radial profile.
        (required: True)

    useReferenceDimensions : bool
        Activate reading reference dimensions for axial profile (`zMin` and `zMax`) from the
        dictionary.
        (default: False; required: False)

    zMin : scalar
        Reference axial coordinate of the bottom of the fuel region (only if
        `useReferenceDimensions` is true).
        (required: False)

    zMax : scalar
        Reference axial coordinate of the top of the fuel region (only if
        `useReferenceDimensions` is true).
        (required: False)

    volumeFraction : scalar
        Fraction of the reference rod present in the local mesh (only if
        `useReferenceDimensions` is true).
        (required: False)
    """
    TYPE: ClassVar[str] = 'timeDependentLhgr'
    timePoints: list[float | int]
    lhgr: list[float | int]
    timeInterpolationMethod: str = 'linear'
    materials: list[str]
    axialProfile: axial_profile.AxialProfile = field(factory=axial_profile.Flat)
    radialProfile: radial_profile.RadialProfile = field(factory=radial_profile.Flat)
    useReferenceDimensions: bool = False
    zMin: float | int | None = None
    zMax: float | int | None = None
    volumeFraction: float | int | None = None
