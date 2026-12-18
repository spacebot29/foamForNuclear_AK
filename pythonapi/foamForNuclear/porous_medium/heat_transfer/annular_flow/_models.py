from foamForNuclear.common import FoamForNuclearDict
from foamForNuclear._attrs_tools import ffn_define
from typing import ClassVar
from attrs import field, validators as v

@ffn_define
class AnnularFlowModel(FoamForNuclearDict):
    TYPE: ClassVar[str] = "none"


@ffn_define
class CachardLiquid(AnnularFlowModel):
    """
    Wall-to-liquid heat transfer of inverted annular film boiling (Cachard,
    as in the TRACE V5.0 theory manual).

    Parameters
    ----------
    wallEmissivity : int | float
        Emissivity of the wall.
    liquidEmissivity : int | float
        Emissivity of the liquid.
    pinDiameter : int | float, optional
        Rod diameter [m], required for a rod bundle.
    geometry : str, optional
        ``"rodBundle"`` (the code's default if None) or ``"tube"``.
    """
    TYPE: ClassVar[str] = "CachardLiquid"
    wallEmissivity: int | float
    liquidEmissivity: int | float
    pinDiameter: int | float | None = None
    geometry: str | None = None


@ffn_define
class CachardVapour(AnnularFlowModel):
    """
    Wall-to-vapour heat transfer of inverted annular film boiling (Cachard,
    as in the TRACE V5.0 theory manual).

    Parameters
    ----------
    pinDiameter : int | float, optional
        Rod diameter [m], required for a rod bundle.
    geometry : str, optional
        ``"rodBundle"`` (the code's default if None) or ``"tube"``.
    """
    TYPE: ClassVar[str] = "CachardVapour"
    pinDiameter: int | float | None = None
    geometry: str | None = None

