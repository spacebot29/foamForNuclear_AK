"""
Oxide thermal conductivity of the oxideLayer corrosion model
(`oxideConductivity` keyword). A model without inputs can also be given by
name, e.g. `oxideConductivity="MATPRO"`.
"""
from __future__ import annotations

from typing import ClassVar, Literal
from attrs import field
from foamForNuclear._attrs_tools import ffn_define
from foamForNuclear.common import FoamForNuclearDict


#: Names accepted for `oxideConductivity` as a word
OxideConductivityName = Literal["Kingery", "MATPRO"]


@ffn_define
class OxideConductivity(FoamForNuclearDict):
    """
    Base oxide thermal conductivity model, selected with `type`.
    """


@ffn_define
class Constant(OxideConductivity):
    """
    Constant oxide thermal conductivity.


    Options
    -------
    k : scalar
        Oxide thermal conductivity (W/m/K).
        (required: True)
    """
    TYPE: ClassVar[str] = "constant"
    k: float | int = field()


@ffn_define
class Kingery(OxideConductivity):
    """
    Older MATPRO ZOTCON cubic fit of the Kingery data for calcia-stabilised
    zirconia (default).
    """
    TYPE: ClassVar[str] = "Kingery"


@ffn_define
class MATPRO(OxideConductivity):
    """
    MATPRO linear fit for black oxide layers (FALCON MOD01, Eq. 5-36).
    """
    TYPE: ClassVar[str] = "MATPRO"
