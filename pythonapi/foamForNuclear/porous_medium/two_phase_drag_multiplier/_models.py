import numpy as np
from foamForNuclear.common import FoamForNuclearDict
from foamForNuclear._attrs_tools import ffn_define
from typing import ClassVar


@ffn_define
class TwoPhaseDragMultiplierModel(FoamForNuclearDict):
    TYPE: ClassVar[str] = "none"


@ffn_define
class LottesFlinn(TwoPhaseDragMultiplierModel):
    """
    Two-phase friction multiplier LottesFlinn.

    Parameters
    ----------
    multiplierFluid : str
        Fluid whose fluid-structure drag is multiplied (the liquid).
    dryoutModel : str, optional
        Wall friction where the liquid vanishes: ``"vapourFloor"`` (the code's
        default if None) or ``"filmBreakdown"`` (TRACE, liquid multiplier fluid
        only). Both need a drag model for the other fluid (the dragModels of its
        fluid-structure pair, fluid1_structure or fluid2_structure).
    criticalFilmThickness : int | float, optional
        Film thickness of the film breakdown [m] (code default 25e-6).
    """
    TYPE: ClassVar[str] = "LottesFlinn"
    multiplierFluid: str
    dryoutModel: str | None = None
    criticalFilmThickness: int | float | None = None


@ffn_define
class LockhartMartinelli(TwoPhaseDragMultiplierModel):
    """
    Two-phase friction multiplier LockhartMartinelli.

    Parameters
    ----------
    multiplierFluid : str
        Fluid whose fluid-structure drag is multiplied (the liquid).
    dryoutModel : str, optional
        Wall friction where the liquid vanishes: ``"vapourFloor"`` (the code's
        default if None) or ``"filmBreakdown"`` (TRACE, liquid multiplier fluid
        only). Both need a drag model for the other fluid (the dragModels of its
        fluid-structure pair, fluid1_structure or fluid2_structure).
    criticalFilmThickness : int | float, optional
        Film thickness of the film breakdown [m] (code default 25e-6).
    """
    TYPE: ClassVar[str] = "LockhartMartinelli"
    multiplierFluid: str
    dryoutModel: str | None = None
    criticalFilmThickness: int | float | None = None


@ffn_define
class Kaiser88(TwoPhaseDragMultiplierModel):
    """
    Two-phase friction multiplier Kaiser88.

    Parameters
    ----------
    multiplierFluid : str
        Fluid whose fluid-structure drag is multiplied (the liquid).
    dryoutModel : str, optional
        Wall friction where the liquid vanishes: ``"vapourFloor"`` (the code's
        default if None) or ``"filmBreakdown"`` (TRACE, liquid multiplier fluid
        only). Both need a drag model for the other fluid (the dragModels of its
        fluid-structure pair, fluid1_structure or fluid2_structure).
    criticalFilmThickness : int | float, optional
        Film thickness of the film breakdown [m] (code default 25e-6).
    """
    TYPE: ClassVar[str] = "Kaiser88"
    multiplierFluid: str
    dryoutModel: str | None = None
    criticalFilmThickness: int | float | None = None
