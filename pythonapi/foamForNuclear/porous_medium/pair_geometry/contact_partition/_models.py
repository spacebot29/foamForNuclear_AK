from foamForNuclear.checkvalue import check_type
from foamForNuclear.common import OffbeatDict, OpenFOAMDict
from foamForNuclear._attrs_tools import offbeat_define
from typing import ClassVar
from attrs import field


@offbeat_define
class ContactPartitionModel(OffbeatDict):
    TYPE: ClassVar[str] = "none"


@offbeat_define
class ByRegime(ContactPartitionModel):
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
        self.regimes[regimeName] = regimeDict

    def add_constant_regime(
            self,
            regimeName: str,
            value: float
        ) -> None:
        check_type("regimeName", regimeName, str)
        check_type("value", value, (float, int))
        self.add_regime(regimeName, OpenFOAMDict({
            "type": "constant",
            "value": value
        }))


@offbeat_define
class Constant(ContactPartitionModel):
    TYPE: ClassVar[str] = "constant"
    value: float