from foamForNuclear.offbeat_lib import OffbeatDict
from foamForNuclear._attrs_tools import offbeat_define, _to_List_str, _is_number_when_flag
from typing import ClassVar, Optional
from attrs import field
from foamForNuclear.common import List


@offbeat_define
class Failure(OffbeatDict):
    TYPE: ClassVar[str] = "none"


@offbeat_define
class Combined(Failure):
    TYPE: ClassVar[str] = "combined"
    stopIfFailed: bool = False
    criteria: list | List = field(factory=list, converter=_to_List_str)


@offbeat_define
class UO2Matpro(Failure):
    TYPE: ClassVar[str] = "UO2Matpro"
    stopIfFailed: bool = False
    Tmelt: float | int = 3113.0


@offbeat_define
class UPuO2Magni2020(Failure):
    TYPE: ClassVar[str] = "UPuO2Magni2020"
    stopIfFailed: bool = False
    Tmelt: float | int = 3147.0


@offbeat_define
class ZircaloySed(Failure):
    TYPE: ClassVar[str] = "ZircaloySed"
    stopIfFailed: bool = False
    CH: float | int
    crackLength: float | int


@offbeat_define
class ZircaloyOverstrainBISON(Failure):
    TYPE: ClassVar[str] = "ZircaloyOverstrainBISON"
    stopIfFailed: bool = False
    patchNames: list | List = field(converter=_to_List_str)
    hoopStrainLimit: float | int = 0.4


@offbeat_define
class ZircaloyOverstressBISON(Failure):
    TYPE: ClassVar[str] = "ZircaloyOverstressBISON"
    stopIfFailed: bool = False
    patchNames: list | List = field(converter=_to_List_str)


@offbeat_define
class ZircaloyPlasticInstabilityBISON(Failure):
    TYPE: ClassVar[str] = "ZircaloyPlasticInstabilityBISON"
    stopIfFailed: bool = False
    patchNames: list | List = field(converter=_to_List_str)
    burstStrainRate: float | int = 2.78e-2


@offbeat_define
class ZircaloyRiaJernkvistModified(Failure):
    TYPE: ClassVar[str] = "ZircaloyRiaJernkvistModified"
    stopIfFailed: bool = False
    phi: float | int
    meanHydrogenConcentration: float | int
    rimThicknessReductionFactor: bool = False
    rimThickness: Optional[float | int] = field(default=None, validator=_is_number_when_flag("rimThicknessReductionFactor"))
    cladOuterRadius: Optional[float | int] = field(default=None, validator=_is_number_when_flag("rimThicknessReductionFactor"))
    rimHydrogenConcentration: Optional[float | int] = field(default=None, validator=_is_number_when_flag("rimThicknessReductionFactor"))
