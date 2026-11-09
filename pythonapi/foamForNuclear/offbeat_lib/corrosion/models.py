from __future__ import annotations

from collections.abc import Mapping
from typing import ClassVar
from attrs import field
from foamForNuclear._attrs_tools import ffn_define
from foamForNuclear.common import FoamForNuclearDict, OpenFOAMDict

from . import kinetics as _kinetics
from . import oxideConductivity as _oxideConductivity


@ffn_define
class CorrosionModel(FoamForNuclearDict):
    """
    Base corrosion model of one patch, selected with `type`. The `corrosion`
    entry of the solver is a dict keyed by patch name, e.g.
    `{"cladOuter": OxideLayer(kinetics="EpriKwuCe")}`; no entry means no
    corrosion.
    """


@ffn_define
class OxideLayer(CorrosionModel):
    """
    Waterside oxide layer on one patch. The oxide layer resistance enters
    the thermal solution through the `resistiveLayer` condition of `k`
    (installed by the model), and the oxide thickness is updated with the
    selected kinetics at the metal/oxide interface temperature.


    Options
    -------
    kinetics : str | kinetics.OxidationKinetics
        Oxidation kinetics: a name for a model without inputs
        (`"EpriKwuCe"`) or a class of `corrosion.kinetics`
        (`kinetics.EpriSli(highT="BakerJust", Li=2.2, Sn=1.3, Fe=50)`).
        (required: True)

    oxideConductivity : str | oxideConductivity.OxideConductivity
        Oxide thermal conductivity: `"Kingery"`, `"MATPRO"` or
        `oxideConductivity.Constant(k=...)`.
        (default: 'Kingery'; required: False)
    """
    TYPE: ClassVar[str] = "oxideLayer"
    kinetics: _kinetics.KineticsName | _kinetics.OxidationKinetics
    oxideConductivity: (_oxideConductivity.OxideConductivityName
                        | _oxideConductivity.OxideConductivity) = "Kingery"


def _to_patch_dict(value) -> OpenFOAMDict | None:
    """Patch name -> CorrosionModel; plain mappings (import) are converted."""
    if value is None:
        return None
    if not isinstance(value, Mapping):
        raise TypeError(
            "corrosion must be a dict {patch name: corrosion model}, e.g. "
            "{'cladOuter': corrosion.OxideLayer(kinetics='EpriKwuCe')}; "
            f"got {type(value).__name__}")
    d = OpenFOAMDict()
    for name, model in value.items():
        if isinstance(model, Mapping) and not isinstance(model, FoamForNuclearDict):
            model = CorrosionModel._from_mapping(
                model, key_path=("corrosion", name), strict=True)
        if not isinstance(model, CorrosionModel):
            raise TypeError(f"corrosion['{name}'] must be a CorrosionModel "
                            f"(e.g. OxideLayer), got {type(model).__name__}")
        d[name] = model
    return d


def from_mapping(section) -> OpenFOAMDict | None:
    """
    Corrosion entry of an imported solverDict: patch dictionaries, or a word
    (`none` and the deprecated `fromLatestTime`/`constant`) for no corrosion.
    """
    if not isinstance(section, Mapping) or not section:
        return None
    if "type" in section and not isinstance(section["type"], Mapping):
        if section["type"] != "byPatch":
            return None
        section = section.get("patches", {})
    return _to_patch_dict({
        name: CorrosionModel._from_mapping(sub, key_path=("corrosion", name))
        for name, sub in section.items()
    })
