# AUTO-GENERATED FILE. DO NOT EDIT BY HAND.
# Generated from OFFBEAT/OpenFOAM YAML docs + C++ TypeName/inheritance.

from __future__ import annotations
from typing import Any, ClassVar
from attrs import field
from foamForNuclear._attrs_tools import ffn_define
from foamForNuclear.common import FoamForNuclearDict

@ffn_define
class DensificationModel(FoamForNuclearDict):
    """
    Base class for densification models.

    The base model has type `none`. When selected, densification is not modeled,
    but the field `epsilonDensification` is still created and registered.

    If an `epsilonDensification` field file is provided in the starting time folder,
    it is read and used; otherwise the field is initialized to zero.
    """
    TYPE: ClassVar[str] = 'none'

Densification = DensificationModel  # alias

@ffn_define
class Empirical(Densification):
    """
    Empirical densification model.

    The fuel density tends toward a final densification state as an exponential
    function of burnup. The user provides:
    - the final density increase due to densification
    - a time constant controlling how fast densification evolves with burnup


    Options
    -------
    burnupName : word
        Name of the burnup field to read from the mesh registry.
        (default: 'Bu'; required: False)

    densityFraction : scalar
        Initial density fraction (relative density) used by the model.
        If omitted, inherited from the parent material dict (hard fallback: 0.95).
        (required: False)

    densificationDensityChange : scalar
        Final density increase due to densification in percent (model parameter).
        (required: True)

    densificationTimeConstant : scalar
        Time constant controlling densification evolution with burnup in MWd/t
        (model parameter).
        (required: True)
    """
    TYPE: ClassVar[str] = 'empirical'
    burnupName: str = 'Bu'
    densityFraction: float | int | None = None
    densificationDensityChange: float | int
    densificationTimeConstant: float | int

@ffn_define
class UO2Frapcon(Densification):
    """
    Densification model derived from FRAPCON correlations for UO$_2$ fuel.


    Options
    -------
    burnupName : word
        Name of the burnup field to read from the mesh registry.
        (default: 'Bu'; required: False)

    densityFraction : scalar
        Initial density fraction (relative density) used by the model.
        If omitted, inherited from the parent material dict (hard fallback: 0.95).
        (required: False)

    Tsintering : scalar
        Sintering temperature used by the correlation [K].
        (default: 1800; required: False)

    resinteringDensityChange : scalar
        Density change associated with re-sintering (model parameter).
        (required: True)

    par1 : scalar
        Correlation parameter.
        (default: 22.2; required: False)

    par2 : scalar
        Correlation parameter.
        (default: 1453; required: False)

    par3 : scalar
        Correlation parameter.
        (default: 66.6; required: False)

    par4 : scalar
        Correlation parameter.
        (default: 2.0; required: False)

    par5 : scalar
        Correlation parameter.
        (default: 35.0; required: False)

    par6 : scalar
        Correlation parameter.
        (default: 3.0; required: False)
    """
    TYPE: ClassVar[str] = 'UO2Frapcon'
    burnupName: str = 'Bu'
    densityFraction: float | int | None = None
    Tsintering: float | int = 1800.0
    resinteringDensityChange: float | int
    par1: float | int = 22.2
    par2: float | int = 1453.0
    par3: float | int = 66.6
    par4: float | int = 2.0
    par5: float | int = 35.0
    par6: float | int = 3.0

@ffn_define
class UO2Escore(Densification):
    """
    Densification model derived from the ESCORE correlation for UO$_2$ fuel,
    as documented in the FALCON theory manual (eq. 5-22 to 5-24). Applied
    incrementally by re-anchoring the isotherm curve at the previous step's
    previous step's volumetric change and stepping forward by the current step's
    burnup increment, so that the model stays consistent even when the
    temperature-dependent isotherm parameter C changes step to step.

    Options
    -------
    burnupName : word
        Name of the burnup field to read from the mesh registry.
        (default: 'Bu'; required: False)

    maxDensityChange : scalar
        Total densification possible, deltaRhoD [%TD].
        (required: True)

    densificationBurnup : scalar
        Burnup at which densification is complete, BuD [MWd/MTU].
        (required: True)

    temperatureDependent : bool
        If true, uses the temperature-dependent isotherm parameter C (eq.
        5-24, C=1.0 above 750 degC, C=7.2-4.3*(Tf-25)/500 below). If false,
        uses the temperature-independent C=1.0 (eq. 5-23) always.
        (default: True; required: False)
    """
    TYPE: ClassVar[str] = 'UO2Escore'
    burnupName: str = 'Bu'
    maxDensityChange: float | int
    densificationBurnup: float | int
    temperatureDependent: bool = True
