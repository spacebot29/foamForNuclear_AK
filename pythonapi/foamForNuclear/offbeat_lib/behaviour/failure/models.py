from foamForNuclear.offbeat_lib import OffbeatDict
from foamForNuclear._attrs_tools import offbeat_define, _to_List_str, _is_number_when_flag
from typing import ClassVar, Optional
from attrs import field
from foamForNuclear.common import List


@offbeat_define
class FailureModel(OffbeatDict):
    TYPE: ClassVar[str] = "none"
    stopIfFailed: bool = False


@offbeat_define
class Combined(FailureModel):
    TYPE: ClassVar[str] = "combined"
    criteria: list | List = field(factory=list, converter=_to_List_str)


@offbeat_define
class UO2MATPRO(FailureModel):
    TYPE: ClassVar[str] = "UO2MATPRO"
    Tmelt: float | int = 3113.0


@offbeat_define
class UPuO2Magni2020(FailureModel):
    TYPE: ClassVar[str] = "UPuO2Magni2020"
    Tmelt: float | int = 3147.0


@offbeat_define
class ZyCSED(FailureModel):
    TYPE: ClassVar[str] = "ZyCSED"
    CH: float | int
    crackLength: float | int


@offbeat_define
class ZyOverstrainBISON(FailureModel):
    TYPE: ClassVar[str] = "ZyOverstrainBISON"
    patchNames: list | List = field(converter=_to_List_str)
    hoopStrainLimit: float | int = 0.4


@offbeat_define
class ZyOverstressBISON(FailureModel):
    TYPE: ClassVar[str] = "ZyOverstressBISON"
    patchNames: list | List = field(converter=_to_List_str)


@offbeat_define
class ZyPlasticInstabilityBISON(FailureModel):
    TYPE: ClassVar[str] = "ZyPlasticInstabilityBISON"
    patchNames: list | List = field(converter=_to_List_str)
    burstStrainRate: float | int = 2.78e-2


@offbeat_define
class ZyRIAJernkvistModified(FailureModel):
    TYPE: ClassVar[str] = "ZyRIAJernkvistModified"
    phi: float | int
    meanHydrogenConcentration: float | int
    rimThicknessReductionFactor: bool = False
    rimThickness: Optional[float | int] = field(default=None, validator=_is_number_when_flag("rimThicknessReductionFactor"))
    cladOuterRadius: Optional[float | int] = field(default=None, validator=_is_number_when_flag("rimThicknessReductionFactor"))
    rimHydrogenConcentration: Optional[float | int] = field(default=None, validator=_is_number_when_flag("rimThicknessReductionFactor"))
