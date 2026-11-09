"""
Distributions of the cracking stress of smearedCracking (`crackingStress`
keyword); a number gives a uniform cracking stress.
"""
from __future__ import annotations

from typing import ClassVar
from foamForNuclear._attrs_tools import ffn_define
from foamForNuclear.common import FoamForNuclearDict


@ffn_define
class CrackingStress(FoamForNuclearDict):
    """
    Base distribution of the cell cracking stress, selected with `type`.
    """


@ffn_define
class Weibull(CrackingStress):
    """
    Cell cracking stress sampled from a Weibull distribution, the same in
    serial and parallel.


    Options
    -------
    mean : scalar
        Mean cracking stress [Pa] without size effect.
        (required: True)

    modulus : scalar
        Weibull modulus (> 0).
        (required: True)

    referenceVolume : scalar
        Reference volume of the size effect [m3]; 0 gives no size effect.
        (default: 0.0; required: False)

    seed : label
        Seed of the sampling.
        (default: 0; required: False)
    """
    TYPE: ClassVar[str] = "Weibull"
    mean: float | int
    modulus: float | int
    referenceVolume: float | int = 0.0
    seed: int = 0
