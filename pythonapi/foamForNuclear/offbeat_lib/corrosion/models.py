from __future__ import annotations

from collections.abc import Mapping
from foamForNuclear._attrs_tools import ffn_define
from typing import ClassVar
from foamForNuclear.common import FoamForNuclearDict, OpenFOAMDict
from attrs import field


def _to_patch_dict(value) -> OpenFOAMDict:
    """Patch name -> CorrosionModel; plain mappings (from import) are converted."""
    d = OpenFOAMDict()
    for name, model in (value or {}).items():
        if isinstance(model, Mapping) and not isinstance(model, OpenFOAMDict):
            model = CorrosionModel._from_mapping(model)
        d[name] = model
    return d


@ffn_define
class Corrosion(FoamForNuclearDict):
    """
    Corrosion of the cladding (`corrosion` dictionary of solverDict). The
    base type `none` neglects corrosion; for a fixed oxide layer use ByPatch
    with ZircaloyOuterCorrosion and oxidation kinetics `none`.


    Options
    -------
    updateMesh : bool
        Move the mesh with the oxide growth (not used by the current models).
        (default: False; required: False)
    """
    TYPE: ClassVar[str] = "none"
    updateMesh: bool = False


@ffn_define
class ByPatch(Corrosion):
    """
    Corrosion computed with one corrosion model per patch.


    Options
    -------
    patches : dict[str, CorrosionModel]
        Patch name -> corrosion model (e.g. ZircaloyOuterCorrosion).
        (required: True)
    """
    TYPE: ClassVar[str] = "byPatch"
    patches: OpenFOAMDict = field(factory=OpenFOAMDict, converter=_to_patch_dict)


@ffn_define
class OxidationKinetics(FoamForNuclearDict):
    """
    Oxidation kinetics of ZircaloyOuterCorrosion, given as
    `type="<lowT>|<highT>"`. Low-temperature models: `EPRI-KWU-CE`,
    `EPRI-SLI`, `MATPRO-CORROS-PWR`, `MATPRO-CORROS-BWR`. High-temperature
    models: `Baker-Just`, `Cathcart-Pawel-Prater-Courtright`,
    `Leistikov-Prater-Courtright`. `none` keeps the oxide thickness of the
    start time (no growth).


    Options
    -------
    type : str
        Kinetics models, `"<lowT>|<highT>"`, or `none`.
        (required: True)

    Li : scalar
        Coolant lithium concentration (ppm). Required only by `EPRI-SLI`.
        (required: False)

    Sn : scalar
        Cladding tin content (wt.%). Required only by `EPRI-SLI`.
        (required: False)

    Fe : scalar
        Fraction of dissolved iron particles (%). Required only by `EPRI-SLI`.
        (required: False)
    """
    type: str = field()
    Li: float | int | None = None
    Sn: float | int | None = None
    Fe: float | int | None = None

    def __attrs_post_init__(self):
        self.type = self.type.strip('"')
        if self.type.split("|")[0] == "EPRI-SLI":
            missing = [k for k in ("Li", "Sn", "Fe") if getattr(self, k) is None]
            if missing:
                raise ValueError(f"EPRI-SLI kinetics needs {', '.join(missing)}")
        super().__attrs_post_init__()

    def _update_fields(self) -> None:
        super()._update_fields()
        self._of["type"] = f'"{self.type}"'


@ffn_define
class CorrosionModel(FoamForNuclearDict):
    """
    Base corrosion model of one patch (entry of `ByPatch.patches`).
    """


@ffn_define
class ZircaloyOuterCorrosion(CorrosionModel):
    """
    Water-side oxidation of Zircaloy cladding on one patch. The oxide layer
    resistance enters the thermal solution through the `resistiveLayer`
    condition of `k` (installed by the model), and the oxide thickness is
    updated with the selected kinetics at the metal/oxide interface
    temperature.


    Options
    -------
    oxidationKinetics : OxidationKinetics
        Oxidation kinetics models.
        (required: True)

    oxideConductivity : OxideConductivityModel
        Oxide thermal conductivity model. If None, the C++ default
        (`Kingery`) is used.
        (required: False)
    """
    TYPE: ClassVar[str] = "ZircaloyOuterCorrosion"
    oxidationKinetics: OxidationKinetics = field()
    oxideConductivity: OxideConductivityModel | None = None


@ffn_define
class OxideConductivityModel(FoamForNuclearDict):
    """
    Base oxide thermal conductivity model, given as the `oxideConductivity`
    dictionary of the ZircaloyOuterCorrosion model.
    """


@ffn_define
class ConstantOxideConductivity(OxideConductivityModel):
    """
    Constant oxide thermal conductivity.


    Options
    -------
    k : scalar
        Oxide thermal conductivity (W/m/K).
        (required: True)
    """
    TYPE: ClassVar[str] = "constant"
    k: float | int = field()


@ffn_define
class KingeryOxideConductivity(OxideConductivityModel):
    """
    Older MATPRO ZOTCON cubic fit of the Kingery data for calcia-stabilised
    zirconia (default).
    """
    TYPE: ClassVar[str] = "Kingery"


@ffn_define
class MATPROOxideConductivity(OxideConductivityModel):
    """
    MATPRO linear fit for black oxide layers (FALCON MOD01, Eq. 5-36).
    """
    TYPE: ClassVar[str] = "MATPRO"
