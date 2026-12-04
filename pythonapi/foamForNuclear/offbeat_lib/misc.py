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
    energyPerFission: float | None = None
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
class AndersonMixing(FoamForNuclearDict):
    """
    Anderson mixing of the inner displacement loop (``accelerationScheme`` of
    ``stressAnalysis``)

    See andersonMixingScheme.yaml for the options reference.

    Parameters
    ----------
    order : int
        Number of previous iterates in the combination
    type : str
        andersonMixing
    alpha : float
        Blending coefficient of the mixed update
    diagonalFactor : float
        Relative increase of the diagonal of the least-squares matrix
    """

    order: int
    type: str = "andersonMixing"
    alpha: float = 1.0
    diagonalFactor: float = 1e-4


@ffn_define
class StressAnalysis(FoamForNuclearDict):
    """
    StressAnalysis object

    Parameters
    ----------
    nCorrectors : int | dict[str, int]
    maxOuterIter : int
    referencePairs : List | list | np.ndarray
    accelerationScheme : AndersonMixing | None
    removeRigidRotation : bool
        Remove the mean rigid rotation after each solve (small strain, 2D
        planar or 3D only; error on wedge and 1D meshes).
    D : Vector
    DD : Vector
        Tolerance for the incremental displacement (updated mechanics solvers).
    T : float
    relD : float
    relT : float
    """
    
    nCorrectors: dict[str, int] | int = 1
    maxOuterIter: int = 100
    referencePairs: list | List = field(factory=list, converter=_to_List_tuple2_float)
    accelerationScheme: AndersonMixing | None = None
    removeRigidRotation: bool | None = None
    D: list | List = field(default=attr.Factory(lambda self: List([1e-5, 1e-5, 1e-5]), takes_self=True), converter=_to_List_float)
    DD: list | List | None = field(default=None, converter=attr.converters.optional(_to_List_float))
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