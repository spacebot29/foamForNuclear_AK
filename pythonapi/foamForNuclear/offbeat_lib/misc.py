from __future__ import annotations

import attrs as attr
from attrs import field, validators as v
from foamForNuclear._attrs_tools import ffn_define, _to_List_float, _to_List_str, _is_number_when_flag
from foamForNuclear._attrs_tools import _to_List_tuple_float, _to_List_tuple2_float, _resolve_type, _to_Vector
from typing import ClassVar

import foamForNuclear
from foamForNuclear.common import *
import foamForNuclear.common

#==============================================================================*

@ffn_define
class ThermoMechanicsCouplingOptions(FoamForNuclearDict):
    correctTFromTH: bool = False
    correctDispForNeutro: bool = False


@ffn_define
class GlobalOptions(FoamForNuclearDict):
    pinDirection: list[float | int] | None = None
    reactorType: str | None = None
    angularFraction: float | None = None
    linkedFuel: bool = False


#==============================================================================*
# Element transport solver

@ffn_define
class ElementTransportSolver(FoamForNuclearDict):
    TYPE: ClassVar[str] = "fromLatestTime"


@ffn_define
class ByListElementTransportSolver(ElementTransportSolver):
    TYPE: ClassVar[str] = "byList"
    solvers: list | List = field(factory=list, converter=_to_List_str)
  

#==============================================================================*
# Stress Analysis

@ffn_define
class RigidModes(FoamForNuclearDict):
    """
    Free rigid-body modes of each body (``rigidModes`` of ``stressAnalysis``)

    See rigidModeRemoval.yaml for the options reference.

    Parameters
    ----------
    type : str
        none | spring | perBody
    springFactor : float
        Spring coefficient relative to the matrix diagonal (type spring)
    twistFactor : float | None
        Spring factor of the twist (default springFactor)
    lateralFactor : float | None
        Spring factor of the lateral translation (default springFactor)
    axialFactor : float | None
        Spring factor of the axial translation (default springFactor)
    twist : bool
    lateral : bool
    lateralAnchor : str
        zero | oldTime (lateral spring anchor, type spring)
    axial : bool
    axis : Vector
    patches : list[str] | None
    report : bool
    """

    type: str = "none"
    springFactor: float = 0.01
    twistFactor: float | None = None
    lateralFactor: float | None = None
    axialFactor: float | None = None
    twist: bool = True
    lateral: bool = False
    lateralAnchor: str = "zero"
    axial: bool = False
    axis: list | List = field(default=attr.Factory(lambda self: List([0, 0, 1]), takes_self=True), converter=_to_List_float)
    patches: list | List | None = field(default=None, converter=attr.converters.optional(_to_List_str))
    report: bool = True


@ffn_define
class StressAnalysis(FoamForNuclearDict):
    """
    StressAnalysis object

    Parameters
    ----------
    nCorrectors : int | dict[str, int]
    maxOuterIter : int
    referencePairs : List | list | np.ndarray
    rigidModes : RigidModes | None
    D : Vector
    T : float
    relD : float
    relT : float
    """
    
    nCorrectors: dict[str, int] | int = 1
    maxOuterIter: int = 100
    referencePairs: list | List = field(factory=list, converter=_to_List_tuple2_float)
    rigidModes: RigidModes | None = None
    D: list | List = field(default=attr.Factory(lambda self: List([1e-5, 1e-5, 1e-5]), takes_self=True), converter=_to_List_float)
    T: float = 1e-5
    neutronFlux0: float = 1e-5
    useRelResD: bool = False
    useRelResT: bool = False
    useRelResNeutronFlux0: bool = False
    relD: float | None = field(default=None, validator=_is_number_when_flag("useRelResD"))
    relT: float | None = field(default=None, validator=_is_number_when_flag("useRelResT"))
    relneutronFlux0: float | None = field(default=None, validator=_is_number_when_flag("useRelResNeutronFlux0"))
    absErrD: float | int | None = None
    absErrT: float | int | None = None