# AUTO-GENERATED FILE. DO NOT EDIT BY HAND.
# Generated from OFFBEAT/OpenFOAM YAML docs + C++ TypeName/inheritance.

from __future__ import annotations
from typing import Any, ClassVar
from attrs import field
from foamForNuclear._attrs_tools import ffn_define
from foamForNuclear.common import FoamForNuclearDict

@ffn_define
class DensityModel(FoamForNuclearDict):
    """
    Mother class for density models.
    """
    TYPE: ClassVar[str] = 'density'

Density = DensityModel  # alias

@ffn_define
class MolybdenumConstant(Density):
    """
    Class to set Molybdenum density to a constant input value.


    Options
    -------
    densityValue : scalar
        Option read by the model.
        (default: 10280; required: False)
    """
    TYPE: ClassVar[str] = 'MolybdenumConstant'
    densityValue: float | int = 10280.0

@ffn_define
class UO2Constant(Density):
    """
    Class to set UO2 density to a constant input value.


    Options
    -------
    densityFraction : scalar
        Fraction of theoretical density.
        Optional override. If not provided here, the value is read from the
        material base dictionary (preferred).
        (required: False)

    theoreticalDensity : scalar
        Theoretical density.
        Optional override. If not provided here, the value is read from the
        material base dictionary (preferred).
        (required: False)
    """
    TYPE: ClassVar[str] = 'UO2Constant'
    densityFraction: float | int | None = None
    theoreticalDensity: float | int | None = None

@ffn_define
class UPuO2Constant(Density):
    """
    Class modelling the constant density of (U,Pu)O2 MOX fuel.


    Options
    -------
    densityFraction : scalar
        Fraction of theoretical density.
        Optional override. If not provided here, the value is read from the
        material base dictionary (preferred).
        (required: False)

    theoreticalDensity : scalar
        Theoretical density.
        Optional override. If not provided here, the value is read from the
        material base dictionary (preferred).
        (required: False)
    """
    TYPE: ClassVar[str] = 'UPuO2Constant'
    densityFraction: float | int | None = None
    theoreticalDensity: float | int | None = None

@ffn_define
class Constant(Density):
    """
    Model for constant density. The value is read from dictionary.


    Options
    -------
    value : scalar
        Density value in kg/m^3
        (required: True)
    """
    TYPE: ClassVar[str] = 'constant'
    value: float | int

@ffn_define
class ZircaloyIaea(Density):
    """
    Zircaloy density from the IAEA correlation, evaluated once at the
    reference temperature Tref of the material and kept constant (the thermal
    expansion enters through the strain). See densityIaeaZircaloy.yaml.


    Options
    -------
    par1 : scalar
        Option read by the model.
        (default: 6595.2; required: False)

    par2 : scalar
        Option read by the model.
        (default: 0.1477; required: False)

    par3 : scalar
        Option read by the model.
        (default: 6690.0; required: False)

    par4 : scalar
        Option read by the model.
        (default: 0.1855; required: False)
    """
    TYPE: ClassVar[str] = 'ZircaloyIaea'
    par1: float | int = 6595.2
    par2: float | int = 0.1477
    par3: float | int = 6690.0
    par4: float | int = 0.1855

@ffn_define
class Polynomial(Density):
    r"""
    The `polynomial` density model gives the density as a polynomial of the
    temperature, in every cell of the material. It is meant for materials
    without a dedicated correlation in the library, such as a structural steel
    with temperature-dependent properties.

    The coefficients are in SI units with the temperature in K: $a_i$ has the
    unit of the density (kg/m3) divided by $\\mathrm{K}^i$. A correlation written
    in degrees Celsius is entered with `T0 273.15`. A single coefficient gives a
    constant density, identical to the `constant` model.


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
class Steel1515TiSchumann(Density):
    """
    15-15Ti density from the Schumann (1970) correlation, evaluated once at
    the reference temperature Tref of the material and kept constant (the
    thermal expansion enters through the strain). See
    densitySchumann1515Ti.yaml.


    Options
    -------
    par1 : scalar
        Option read by the model.
        (default: 7900.0; required: False)
    """
    TYPE: ClassVar[str] = 'Steel1515TiSchumann'
    par1: float | int = 7900.0
