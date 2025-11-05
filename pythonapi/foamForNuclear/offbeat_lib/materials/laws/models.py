from foamForNuclear.offbeat_lib import OffbeatDict
from foamForNuclear._attrs_tools import offbeat_define
from typing import ClassVar
from foamForNuclear.common import Table
from .creep import *
from .yield_stress import *


@offbeat_define
class ConstitutiveLaw(OffbeatDict):
    TYPE: ClassVar[str] = "none"


@offbeat_define
class Elasticity(ConstitutiveLaw):
    TYPE: ClassVar[str] = "elasticity"


@offbeat_define
class FastNeutronGPLS(ConstitutiveLaw):
    TYPE: ClassVar[str] = "fastNeutronGPLS"
    phi: float | int
    zeta: float | int
    relax: float | int = 1.0
    theta: float | int = 0.5
    error: float | int = 1e-8
    max_iter: int = 2500


@offbeat_define
class HydrogenGPLS(ConstitutiveLaw):
    TYPE: ClassVar[str] = "hydrogenGPLS"
    relax: float | int = 1.0
    theta: float | int = 0.5
    error: float | int = 1e-8
    max_iter: int = 2500


@offbeat_define
class HyperElasticity(ConstitutiveLaw):
    TYPE: ClassVar[str] = "hyperElasticity"


@offbeat_define
class HyperElasticMisesPlasticCreep(ConstitutiveLaw):
    TYPE: ClassVar[str] = "hyperElasticMisesPlasticCreep"
    creep: Creep = field(factory=Creep)


@offbeat_define
class misesPlasticity(ConstitutiveLaw):
    TYPE: ClassVar[str] = "misesPlasticity"
    yieldStress: YieldStress = field(factory=YieldStress)


@offbeat_define
class misesPlasticCreep(misesPlasticity):
    TYPE: ClassVar[str] = "misesPlasticCreep"
    creep: Creep = field(factory=Creep)


@offbeat_define
class NeoHookeanElasticity(ConstitutiveLaw):
    TYPE: ClassVar[str] = "neoHookeanElasticity"


@offbeat_define
class NeoHookeanMisesPlasticity(ConstitutiveLaw):
    TYPE: ClassVar[str] = "neoHookeanMisesPlasticity"
    plasticStrainVsYieldStress: Table | None = None   