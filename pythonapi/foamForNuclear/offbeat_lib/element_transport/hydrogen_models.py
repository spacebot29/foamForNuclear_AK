from __future__ import annotations

from collections.abc import Mapping
from typing import ClassVar
from attrs import field
from foamForNuclear._attrs_tools import ffn_define
from foamForNuclear.common import FoamForNuclearDict, OpenFOAMDict, List
from foamForNuclear.offbeat_lib.misc import ElementTransportSolver


# ----------------------------------------------------------------------------
# TSSd models (TSSd dictionary of each HSolverOptions/materials entry)

@ffn_define
class TSSdModel(FoamForNuclearDict):
    """
    Base terminal solid solubility for dissolution (TSSd) model.
    """


@ffn_define
class TSSdBison(TSSdModel):
    """TSSd as in BISON (default)."""
    TYPE: ClassVar[str] = "Bison"


@ffn_define
class TSSdDXD4Liner(TSSdModel):
    """TSSd for the DXD4 liner."""
    TYPE: ClassVar[str] = "DXD4Liner"


@ffn_define
class TSSdGeneric(TSSdModel):
    """
    Arrhenius TSSd, TSSd = TSSd0 exp(-Qd/(R T)).


    Options
    -------
    TSSd0 : scalar
        Pre-exponential factor (wt.ppm).
        (required: True)

    Qd : scalar
        Activation energy (J/mol).
        (required: True)
    """
    TYPE: ClassVar[str] = "Generic"
    TSSd0: float | int = field()
    Qd: float | int = field()


@ffn_define
class TSSdKammenzind(TSSdModel):
    """TSSd from Kammenzind."""
    TYPE: ClassVar[str] = "Kammenzind"


@ffn_define
class TSSdMcMinn(TSSdModel):
    """TSSd from McMinn."""
    TYPE: ClassVar[str] = "McMinn"


@ffn_define
class TSSdMerlino(TSSdModel):
    """TSSd from Merlino."""
    TYPE: ClassVar[str] = "Merlino"


@ffn_define
class TSSdUneZr2(TSSdModel):
    """TSSd from Une for Zircaloy-2."""
    TYPE: ClassVar[str] = "UneZr2"


@ffn_define
class TSSdUneZrLiner(TSSdModel):
    """TSSd from Une for the Zr liner."""
    TYPE: ClassVar[str] = "UneZrLiner"


# ----------------------------------------------------------------------------
# TSSp models (TSSp dictionary of each HSolverOptions/materials entry)

@ffn_define
class TSSpModel(FoamForNuclearDict):
    """
    Base terminal solid solubility for precipitation (TSSp) model.
    """


@ffn_define
class TSSpBison(TSSpModel):
    """TSSp as in BISON (default)."""
    TYPE: ClassVar[str] = "Bison"


@ffn_define
class TSSpDXD4Liner(TSSpModel):
    """TSSp for the DXD4 liner."""
    TYPE: ClassVar[str] = "DXD4Liner"


@ffn_define
class TSSpGeneric(TSSpModel):
    """
    Arrhenius TSSp, TSSp = TSSp0 exp(-Qp/(R T)).


    Options
    -------
    TSSp0 : scalar
        Pre-exponential factor (wt.ppm).
        (required: True)

    Qp : scalar
        Activation energy (J/mol).
        (required: True)
    """
    TYPE: ClassVar[str] = "Generic"
    TSSp0: float | int = field()
    Qp: float | int = field()


@ffn_define
class TSSpKammenzind(TSSpModel):
    """TSSp from Kammenzind."""
    TYPE: ClassVar[str] = "Kammenzind"


@ffn_define
class TSSpMcMinn(TSSpModel):
    """TSSp from McMinn."""
    TYPE: ClassVar[str] = "McMinn"


@ffn_define
class TSSpMerlinoExp(TSSpModel):
    """TSSp from Merlino (exponential fit)."""
    TYPE: ClassVar[str] = "MerlinoExp"


@ffn_define
class TSSpMerlinoValue(TSSpModel):
    """TSSp from Merlino (tabulated values)."""
    TYPE: ClassVar[str] = "MerlinoValue"


@ffn_define
class TSSpUneZr2(TSSpModel):
    """TSSp from Une for Zircaloy-2."""
    TYPE: ClassVar[str] = "UneZr2"


@ffn_define
class TSSpUneZrLiner(TSSpModel):
    """TSSp from Une for the Zr liner."""
    TYPE: ClassVar[str] = "UneZrLiner"


# ----------------------------------------------------------------------------
# Hydrogen diffusion coefficient models (HSolverOptions/diffusionCoefficient)

@ffn_define
class HDiffusionCoefficientModel(FoamForNuclearDict):
    """
    Base hydrogen diffusion coefficient model.


    Options
    -------
    effectiveDiffusionCoefficient : bool
        Multiply the diffusion coefficient by (1 - hydride volume fraction).
        (default: False; required: False)
    """
    effectiveDiffusionCoefficient: bool = False


@ffn_define
class HDiffusionCoefficientBison(HDiffusionCoefficientModel):
    """Hydrogen diffusion coefficient as in BISON (default)."""
    TYPE: ClassVar[str] = "Bison"


@ffn_define
class HDiffusionCoefficientGeneric(HDiffusionCoefficientModel):
    """
    Arrhenius diffusion coefficient, D = D0 exp(-Ed/(R T)).


    Options
    -------
    D0 : scalar
        Pre-exponential factor (m2/s).
        (required: True)

    Ed : scalar
        Activation energy (J/mol).
        (required: True)
    """
    TYPE: ClassVar[str] = "Generic"
    D0: float | int = field()
    Ed: float | int = field()


@ffn_define
class HDiffusionCoefficientKammenzind(HDiffusionCoefficientModel):
    """Hydrogen diffusion coefficient from Kammenzind."""
    TYPE: ClassVar[str] = "Kammenzind"


@ffn_define
class HDiffusionCoefficientKearns(HDiffusionCoefficientModel):
    """Hydrogen diffusion coefficient from Kearns."""
    TYPE: ClassVar[str] = "Kearns"


@ffn_define
class HDiffusionCoefficientMallet(HDiffusionCoefficientModel):
    """Hydrogen diffusion coefficient from Mallet."""
    TYPE: ClassVar[str] = "Mallet"


# ----------------------------------------------------------------------------
# Hydride reorientation models (HSolverOptions/hydrideReorientation)

@ffn_define
class HydrideReorientationModel(FoamForNuclearDict):
    """
    Base hydride reorientation model.
    """


@ffn_define
class HydrideReorientationDesquines(HydrideReorientationModel):
    """Hydride reorientation model from Desquines (needs cylindricalStress on)."""
    TYPE: ClassVar[str] = "Desquines"


# ----------------------------------------------------------------------------
# HNGD solver

@ffn_define
class HydrogenMaterial(FoamForNuclearDict):
    """
    TSS models and initial hydrogen of one cellZone (entry of
    `HNGD.materials`). If a TSS model is None, the C++ default (`Bison`) is
    used.


    Options
    -------
    TSSd : TSSdModel
        Terminal solid solubility for dissolution.
        (required: False)

    TSSp : TSSpModel
        Terminal solid solubility for precipitation.
        (required: False)

    initialHydrogen : float
        Initial total hydrogen (wt.ppm) in the cellZone, split into Css and Cpp
        at the first iteration; ignored if the fields at the start time already
        hold hydrogen there. If None, the fields `Css`/`Cpp` (or `Ctot`) are used.
        (required: False)
    """
    TSSd: TSSdModel | None = None
    TSSp: TSSpModel | None = None
    initialHydrogen: float | int | None = None


def _to_material_dict(value) -> OpenFOAMDict:
    """cellZone name -> HydrogenMaterial; plain mappings are converted."""
    d = OpenFOAMDict()
    for zone, mat in (value or {}).items():
        if isinstance(mat, Mapping) and not isinstance(mat, OpenFOAMDict):
            mat = HydrogenMaterial._from_mapping(mat) or HydrogenMaterial()
        d[zone] = mat
    return d


@ffn_define
class HNGD(ElementTransportSolver):
    """
    Hydrogen transport in the cladding with the HNGD model (hydride
    nucleation, growth and dissolution). Writes the `elementTransport`
    dictionary with `solvers (HNGD)` and the `HSolverOptions` sub-dictionary.


    Options
    -------
    materials : dict[str, HydrogenMaterial]
        cellZone name -> TSS models; every entry must match a cellZone.
        (required: True)

    diffusionCoefficient : HDiffusionCoefficientModel
        Hydrogen diffusion coefficient. If None, the C++ default (`Bison`).
        (required: False)

    hydrideReorientation : HydrideReorientationModel
        Hydride reorientation model. If None, no reorientation is computed.
        (required: False)

    Q_star : scalar
        Heat of transport `Q*` (J/mol) of the thermal diffusion term.
        (default: 25500; required: False)

    stressDrivenDiffusion : bool
        Add the stress-driven diffusion flux (needs the mechanics solver).
        (default: False; required: False)

    V_H : scalar
        Partial molar volume of hydrogen (m3/mol).
        (default: 1.7e-06; required: False)
    """
    TYPE: ClassVar[str] = "byList"
    materials: OpenFOAMDict = field(factory=OpenFOAMDict, converter=_to_material_dict)
    diffusionCoefficient: HDiffusionCoefficientModel | None = None
    hydrideReorientation: HydrideReorientationModel | None = None
    Q_star: float | int = 25500
    stressDrivenDiffusion: bool = False
    V_H: float | int = 1.7e-6

    def _update_fields(self) -> None:
        self._of.clear()
        self._of["type"] = "byList"
        self._of["solvers"] = List(["HNGD"])

        opts = OpenFOAMDict()
        opts["Q*"] = self.Q_star
        opts["stressDrivenDiffusion"] = self.stressDrivenDiffusion
        opts["V_H"] = self.V_H
        if self.diffusionCoefficient is not None:
            opts["diffusionCoefficient"] = self.diffusionCoefficient
        if self.hydrideReorientation is not None:
            opts["hydrideReorientation"] = self.hydrideReorientation
        opts["materials"] = self.materials

        self._of["HSolverOptions"] = opts

    @classmethod
    def _from_mapping(cls, section, file_path=None, key_path=()):
        if not section:
            return None

        opts = dict(section.get("HSolverOptions", {}))
        kwargs = {"materials": opts.get("materials", {})}
        if "Q*" in opts:
            kwargs["Q_star"] = opts["Q*"]
        for key in ("stressDrivenDiffusion", "V_H"):
            if key in opts:
                kwargs[key] = opts[key]
        if "diffusionCoefficient" in opts:
            kwargs["diffusionCoefficient"] = \
                HDiffusionCoefficientModel._from_mapping(opts["diffusionCoefficient"])
        if "hydrideReorientation" in opts:
            kwargs["hydrideReorientation"] = \
                HydrideReorientationModel._from_mapping(opts["hydrideReorientation"])

        return cls(**kwargs)
