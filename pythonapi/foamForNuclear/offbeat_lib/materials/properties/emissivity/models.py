# AUTO-GENERATED FILE. DO NOT EDIT BY HAND.
# Generated from OFFBEAT/OpenFOAM YAML docs + C++ TypeName/inheritance.

from __future__ import annotations
from typing import Any, ClassVar
from attrs import field
from foamForNuclear._attrs_tools import ffn_define
from foamForNuclear.common import FoamForNuclearDict

@ffn_define
class EmissivityModel(FoamForNuclearDict):
    """
    Mother class for emissivity models.
    """
    TYPE: ClassVar[str] = 'emissivity'

Emissivity = EmissivityModel  # alias

@ffn_define
class MolybdenumConstant(Emissivity):
    """
    Class to set Molybdenum emissivity to a constant input value.


    Options
    -------
    emissivityValue : scalar
        Constant emissivity value.
        (default: 0.2; required: False)
    """
    TYPE: ClassVar[str] = 'MolybdenumConstant'
    emissivityValue: float | int = 0.2

@ffn_define
class ZircaloyConstant(Emissivity):
    """
    Class to set Zircaloy emissivity to a constant input value.


    Options
    -------
    emissivityValue : scalar
        Constant emissivity value.
        (default: 0.808642; required: False)
    """
    TYPE: ClassVar[str] = 'ZircaloyConstant'
    emissivityValue: float | int = 0.808642

@ffn_define
class Constant(Emissivity):
    """
    Model for constant emissivity. The value is read from dictionary.


    Options
    -------
    value : scalar
        Constant emissivity value.
        (required: True)
    """
    TYPE: ClassVar[str] = 'constant'
    value: float | int

@ffn_define
class Polynomial(Emissivity):
    r"""
    The `polynomial` emissivity model gives the emissivity as a polynomial of
    the temperature, in every cell of the material. It is meant for materials
    without a dedicated correlation in the library, such as a structural steel
    with temperature-dependent properties.

    The coefficients are in SI units with the temperature in K: $a_i$ has the
    unit of the emissivity (-) divided by $\\mathrm{K}^i$. A correlation written
    in degrees Celsius is entered with `T0 273.15`. A single coefficient gives a
    constant emissivity, identical to the `constant` model.


    Options
    -------
    coeffs : list[scalar]
        Coefficients (a0 a1 ... an) of the powers of (T - T0), in SI units
        with T in K. At least one coefficient.
        (required: True)

    T0 : scalar
        Temperature T0 about which the polynomial is written [K].
        (default: 0; required: False)
    """
    TYPE: ClassVar[str] = 'polynomial'
    coeffs: list[float | int]
    T0: float | int = 0.0

@ffn_define
class UO2Relap(Emissivity):
    """
    UO2 emissivity model derived from Relap.


    Options
    -------
    par1 : scalar
        Correlation parameter.
        (default: 0.7856; required: False)

    par2 : scalar
        Correlation parameter.
        (default: 1.5263e-05; required: False)
    """
    TYPE: ClassVar[str] = 'UO2Relap'
    par1: float | int = 0.7856
    par2: float | int = 1.5263e-05
