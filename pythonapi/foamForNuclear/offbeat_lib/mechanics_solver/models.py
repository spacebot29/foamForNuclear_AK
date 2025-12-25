from __future__ import annotations

import attrs

from foamForNuclear._attrs_tools import offbeat_define
from typing import ClassVar
from foamForNuclear.common import OffbeatDict, OpenFOAMDict
from attrs import field, validators as v

# Strain measures (Only for large strain solvers)
_STRAINS_TYPES = {"linear", "EulerAlmansi", "GreenLagrange", "Hencky"}

@offbeat_define
class MechanicsSolver(OffbeatDict):
    TYPE: ClassVar[str] = "fromLatestTime"
    forceSummary: bool = False
    cylindricalStress: bool = False
    sphericalStress: bool = False
    RhieChowCorrection: bool = True
    multiMaterialCorrection: OpenFOAMDict = field(
        default=attrs.Factory(lambda self: OpenFOAMDict({"type": "uniform","defaultWeights": 1}), takes_self=True)) 


@offbeat_define
class SmallStrain(MechanicsSolver):
    TYPE: ClassVar[str] = "smallStrain"


@offbeat_define
class SmallStrainIncrementalUpdated(MechanicsSolver):
    TYPE: ClassVar[str] = "smallStrainIncrementalUpdated"
    updateMesh: bool = True


@offbeat_define
class LargeStrainTotLag(MechanicsSolver):
    TYPE: ClassVar[str] = "largeStrainTotLag"
    strainTensor: str = field(
        default="EulerAlmansi", validator=v.and_(v.instance_of(str), v.in_(_STRAINS_TYPES)))


@offbeat_define
class LargeStrainUpdLag(MechanicsSolver):
    TYPE: ClassVar[str] = "largeStrainUpdLag"
    strainTensor: str = field(
        default="EulerAlmansi", validator=v.and_(v.instance_of(str), v.in_(_STRAINS_TYPES)))