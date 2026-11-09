"""
Oxidation kinetics of the oxideLayer corrosion model (`kinetics` keyword).
A model without inputs can also be given by name, e.g. `kinetics="EpriKwuCe"`.
"""
from __future__ import annotations

from typing import ClassVar, Literal
from foamForNuclear._attrs_tools import ffn_define
from foamForNuclear.common import FoamForNuclearDict


#: Names accepted for `kinetics` as a word (models without required inputs)
KineticsName = Literal[
    "EpriKwuCe", "MatproCorrosPwr", "MatproCorrosBwr", "BakerJust",
    "CathcartPawelPraterCourtright", "LeistikovPraterCourtright", "none",
]

#: Names accepted for `highT`
HighTName = Literal[
    "BakerJust", "CathcartPawelPraterCourtright", "LeistikovPraterCourtright",
]


@ffn_define
class OxidationKinetics(FoamForNuclearDict):
    """
    Base oxidation kinetics model, selected with `type`.
    """


@ffn_define
class LowTemperature(OxidationKinetics):
    """
    Common part of the low-temperature (normal operation) kinetics. Above
    the upper limit of the correlation (673 K) the high-temperature model
    `highT` is also evaluated and the larger oxide thickness is kept.


    Options
    -------
    highT : str
        High-temperature kinetics: `CathcartPawelPraterCourtright` (best
        estimate), `LeistikovPraterCourtright` or `BakerJust` (Appendix K).
        (default: 'CathcartPawelPraterCourtright'; required: False)
    """
    highT: HighTName = "CathcartPawelPraterCourtright"


@ffn_define
class EpriKwuCe(LowTemperature):
    """
    EPRI/KWU/C-E low-temperature kinetics (EPRI NP-2789), 500-673 K, fast
    flux dependent.
    """
    TYPE: ClassVar[str] = "EpriKwuCe"


@ffn_define
class EpriSli(LowTemperature):
    """
    EPRI/SLI low-temperature kinetics of the EPRI PFCC model, 500-673 K.


    Options
    -------
    Li : scalar
        Coolant lithium concentration (ppm).
        (required: True)

    Sn : scalar
        Cladding tin content (wt.%).
        (required: True)

    Fe : scalar
        Fraction of dissolved iron particles (%).
        (required: True)
    """
    TYPE: ClassVar[str] = "EpriSli"
    Li: float | int
    Sn: float | int
    Fe: float | int


@ffn_define
class MatproCorrosPwr(LowTemperature):
    """
    MATPRO-11 CORROS low-temperature kinetics, PWR conditions, 523-673 K.
    """
    TYPE: ClassVar[str] = "MatproCorrosPwr"


@ffn_define
class MatproCorrosBwr(LowTemperature):
    """
    MATPRO-11 CORROS low-temperature kinetics, BWR conditions, 523-673 K.
    """
    TYPE: ClassVar[str] = "MatproCorrosBwr"


@ffn_define
class BakerJust(OxidationKinetics):
    """
    Baker-Just high-temperature (parabolic) kinetics; alone, used at all
    temperatures.
    """
    TYPE: ClassVar[str] = "BakerJust"


@ffn_define
class CathcartPawelPraterCourtright(OxidationKinetics):
    """
    Cathcart-Pawel / Prater-Courtright high-temperature kinetics (Schanz);
    alone, used at all temperatures.
    """
    TYPE: ClassVar[str] = "CathcartPawelPraterCourtright"


@ffn_define
class LeistikovPraterCourtright(OxidationKinetics):
    """
    Leistikov / Prater-Courtright high-temperature kinetics (Schanz); alone,
    used at all temperatures.
    """
    TYPE: ClassVar[str] = "LeistikovPraterCourtright"


@ffn_define
class NoOxidation(OxidationKinetics):
    """
    No oxide growth: the oxide keeps the thickness of the start time
    (pre-oxidised rod).
    """
    TYPE: ClassVar[str] = "none"
