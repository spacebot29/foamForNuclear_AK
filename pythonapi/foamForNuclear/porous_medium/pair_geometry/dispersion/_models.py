from foamForNuclear.checkvalue import check_type
from foamForNuclear.common import OffbeatDict, OpenFOAMDict, List
from foamForNuclear._attrs_tools import offbeat_define, _to_List_any
from attrs import field, validators as v
from typing import ClassVar


@offbeat_define
class DispersionModel(OffbeatDict):
    TYPE: ClassVar[str] = "none"


@offbeat_define
class ByRegime(DispersionModel):
    TYPE: ClassVar[str] = "byRegime"
    regimeMap: str
    regimes: list[OpenFOAMDict] = field(
        factory=list,
        metadata={"ffn_internal": True},
    )

    def _update_fields(self) -> None:
        # First let OffbeatDict build the “normal” dict
        super()._update_fields()

        # Then append each regime as its own sub-dict
        for reg in self.regimes:
            if reg is None:
                continue
            key = getattr(reg, "name", None)
            if not key:
                raise ValueError("Each regime OpenFOAMDict must have a 'name'")
            
            # OffbeatDict/OpenFOAMDict is dict-like, so this adds:
            # key { ... }
            self._of[key] = reg
    
    # TODO: Check if same logic can be replicated with some form of checked-dict type
    def add_regime(
            self,
            regimeName: str,
            regimeDict: OpenFOAMDict
        ) -> None:
        check_type("regimeName", regimeName, str)
        check_type("regimeDict", regimeDict, OpenFOAMDict)
        regimeDict.name = regimeName
        self.regimes.append(regimeDict)

    # def add_constant_regime(
    #         self,
    #         regimeName: str,
    #         dispersedPhaseName: str
    #     ) -> None:
    #     check_type("regimeName", regimeName, str)
    #     check_type("dispersedPhaseName", dispersedPhaseName, str)
    #     self.add_regime(regimeName, OpenFOAMDict({
    #         "type": "constant",
    #         "dispersedPhase": dispersedPhaseName
    #     }))


@offbeat_define
class Constant(DispersionModel):
    TYPE: ClassVar[str] = "constant"
    dispersedPhase: str