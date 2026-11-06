"""
Region solvers of the MHD module of GeN-Foam: ``onePhaseMHD`` (inductionless
liquid-metal flow in an imposed magnetic field) and ``electricalConduction``
(charge conservation in a conducting wall), with the electrical conductivity
model (``sigmaProperties``) and the solver controls of ``fvSolution``.

The MHD module is by I. Morozov (MSc thesis, ETH Zürich, 2026) and
G. Nervi (EPFL).
"""
from __future__ import annotations

import warnings

import numpy as np

import attrs as attr
from attrs import define, field, validators as v

from foamForNuclear._attrs_tools import (
    auto_type_validator, call_method_on_change, _propagate_region_to, ffn_define
)
from foamForNuclear.common import FoamForNuclearDict, OpenFOAMDict, List, addParameter
from foamForNuclear.openfoamFile import OpenFOAMFile
from foamForNuclear.numerics import fvSchemes, fvSolution, fvSolutionSolver
from foamForNuclear.thermo import BaseThermophysicalProperty
from foamForNuclear.turbulence import TurbulenceProperties
from .._solvers import Solver
from ..thermal_hydraulics import ThermalHydraulicsSolver, PimpleOptions


#==============================================================================*
# Helpers

_SIGMA_N_COEFFS = 8


def _foam_number(x) -> str:
    """Exact text of a number: str() for int, the shortest round-trip repr
    for float (no loss of digits)."""
    if isinstance(x, (bool, np.bool_)):
        raise TypeError(f"Expected a number, got a bool ({x!r})")
    if isinstance(x, (int, np.integer)):
        return str(int(x))
    return repr(float(x))


def _to_number_list(value) -> list:
    """Accept a number, a list/tuple or a numpy array; return a list."""
    if isinstance(value, (bool, np.bool_)):
        raise TypeError(f"Expected a number or a list of numbers, got {value!r}")
    if isinstance(value, (int, float, np.integer, np.floating)):
        return [value]
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, (list, tuple)):
        return list(value)
    raise TypeError(f"Expected a number or a list of numbers, got {type(value).__name__}")


def _validate_sigma_coeffs(inst, attribute, value) -> None:
    if not (1 <= len(value) <= _SIGMA_N_COEFFS):
        raise ValueError(
            f"{attribute.name}: give 1 to {_SIGMA_N_COEFFS} coefficients "
            f"a_0 ... a_{_SIGMA_N_COEFFS - 1} of sigma(T) = sum a_i T^i [S/m], "
            f"got {len(value)}")
    for c in value:
        if isinstance(c, (bool, np.bool_)) or not isinstance(c, (int, float, np.integer, np.floating)):
            raise TypeError(f"{attribute.name}: coefficients must be numbers, got {c!r}")


def _to_optional_list(value):
    """None, or an OpenFOAM list "(x y z)" (from a list, tuple or numpy array)."""
    if value is None:
        return None
    if isinstance(value, np.ndarray):
        value = value.tolist()
    return List(list(value))


def _validate_point(inst, attribute, value) -> None:
    if value is None:
        return
    if len(value) != 3:
        raise ValueError(f"{attribute.name} must have 3 components (x y z), got {list(value)}")
    for c in value:
        if isinstance(c, bool) or not isinstance(c, (int, float)):
            raise TypeError(f"{attribute.name} components must be numbers, got {c!r}")


def _validate_cell(inst, attribute, value) -> None:
    if value is None:
        return
    if isinstance(value, bool) or not isinstance(value, int):
        raise TypeError(f"{attribute.name} must be a cell label (int), got {value!r}")
    if value < 0:
        raise ValueError(f"{attribute.name} must be >= 0, got {value}")


def _validate_number(inst, attribute, value) -> None:
    if value is None:
        return
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise TypeError(f"{attribute.name} must be a number, got {value!r}")


def _validate_positive(inst, attribute, value) -> None:
    _validate_number(inst, attribute, value)
    if value is not None and value <= 0:
        raise ValueError(f"{attribute.name} must be positive, got {value}")


def _validate_relaxation(inst, attribute, value) -> None:
    if value is None:
        return
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise TypeError(f"{attribute.name} must be a number, got {value!r}")
    if not (0 < value <= 1):
        raise ValueError(f"{attribute.name} must be in (0, 1], got {value}")


#==============================================================================*
# Electrical conductivity

@define(
    slots=True,
    on_setattr=[attr.setters.convert, attr.setters.validate],
    repr=False,
    kw_only=True,
)
class SigmaModel(OpenFOAMFile):
    """
    Electrical conductivity sigma(T) [S/m] of an MHD region (``sigmaModel``),
    a polynomial of the temperature, written to
    `constant/<region>/sigmaProperties`:

        sigma(T) = sum_{i=0}^{7} a_i T^i

    The file holds exactly 8 coefficients; fewer are completed with zeros.
    Used by :class:`OnePhaseMHD` and :class:`ElectricalConduction`, which set
    the region at export. The MHD conditions of the potential look the field
    up by its name, `sigma`.

    Parameters
    ----------
    sigmaCoeffs : float | int | list[float | int]
        Coefficients a_0 ... a_7 [S/m/K^i], T in K; a single number gives a
        constant conductivity.

    Examples
    --------
    Constant conductivity of PbLi, and a conductivity linear in T ::

        sigma = ffn.solvers.mhd.SigmaModel(sigmaCoeffs=7.89e5)
        sigma = ffn.solvers.mhd.SigmaModel(sigmaCoeffs=[749550, -591.75])
    """
    sigmaCoeffs: list = field(converter=_to_number_list, validator=_validate_sigma_coeffs)

    def __attrs_post_init__(self):
        self.name = "sigmaProperties"
        self.folder = "constant"

    @property
    def is_temperature_dependent(self) -> bool:
        """True if a coefficient other than a_0 is not zero."""
        return any(c != 0 for c in self.sigmaCoeffs[1:])

    def coefficients(self) -> list:
        """The 8 coefficients written to the file."""
        return list(self.sigmaCoeffs) + [0] * (_SIGMA_N_COEFFS - len(self.sigmaCoeffs))

    def value(self, T: float) -> float:
        """sigma at the temperature T [K]."""
        return sum(c * T**i for i, c in enumerate(self.sigmaCoeffs))

    def __repr__(self):
        return f"SigmaModel(sigmaCoeffs={list(self.sigmaCoeffs)})"

    @OpenFOAMFile._write_to_file
    def export_to_openfoam(self, extraEntries: dict | None = None):
        """
        Write `constant/<region>/sigmaProperties`.

        Parameters
        ----------
        extraEntries : dict
            Further entries of the file, written after `sigmaCoeffs` (used by
            :class:`ElectricalConduction` for `uniformT`, `jouleHeating` and
            `lorentzForce`).
        """
        coeffs = " ".join(_foam_number(c) for c in self.coefficients())
        text = addParameter("sigmaCoeffs", f"({coeffs})", isAddExtraLine=True)
        for key, value in (extraEntries or {}).items():
            if isinstance(value, bool):
                text += addParameter(key, value, isAddExtraLine=True)
            else:
                text += addParameter(key, _foam_number(value), isAddExtraLine=True)
        return text


#==============================================================================*
# Solver controls (fvSolution sub-dictionaries)

@ffn_define
class _PotentialReference(FoamForNuclearDict):
    """
    Reference level of the electric potential: needed, and then mandatory,
    only if no condition of `Pot` fixes its value (all walls insulating or
    thin walls, or an isolated wall region). The solver stops with a message
    if it needs a reference and none is given.

    Options
    -------
    PotRefCell : int
        Label of the reference cell (or give `PotRefPoint`).
    PotRefPoint : list[float]
        Point (x y z) [m] in the reference cell (or give `PotRefCell`).
    PotRefValue : float | int
        Potential in the reference cell [V].
    """
    PotRefCell: int | None = field(default=None, validator=_validate_cell)
    PotRefPoint: list[float | int] | None = field(
        default=None, converter=_to_optional_list, validator=_validate_point)
    PotRefValue: float | int | None = field(default=None, validator=_validate_number)

    def check(self) -> None:
        """
        Stop on contradictory entries: OpenFOAM would silently use the cell
        and ignore the point.
        """
        if (self.PotRefCell is not None and self.PotRefPoint is not None):
            raise ValueError("Give PotRefCell or PotRefPoint, not both")


@ffn_define
class MHDOptions(_PotentialReference):
    """
    The optional `onePhaseMHD` sub-dictionary of `system/<region>/fvSolution`.
    Entries left to `None` are not written: the solver uses its defaults. If
    no entry is set, the sub-dictionary is not written.

    Options
    -------
    tightPotentialCoupling : bool
        Also solve the potential in the further sweeps of a region-coupling
        loop (`picardLoopNoFluid`), and add its residual to the coupling
        residuals (solver default `false`). To iterate the electric coupling
        with a wall region within a time step, set it in both regions: here
        and in the `ElectricalConductionOptions` of the wall. Without it in
        the wall, the wall potential is solved once per time step.
    allowThinWallCorners : bool
        Run although a cell has current-carrying thin-wall conditions on two
        faces; the run stops otherwise (solver default `false`).
    nonOrthCurrentRelaxation : float
        Under-relaxation of the cell current in the non-orthogonal correction
        of the face current, in (0, 1] (solver default: min(0.5, cos^2) of
        the largest non-orthogonality of the mesh).
    PotRefCell : int
        Label of the reference cell of the potential (or `PotRefPoint`).
    PotRefPoint : list[float]
        Point (x y z) [m] in the reference cell (or `PotRefCell`).
    PotRefValue : float | int
        Potential in the reference cell [V].

    The reference entries are needed, and then mandatory, only if no
    condition of `Pot` fixes its value (e.g. insulating or thin Hartmann
    walls).
    """
    tightPotentialCoupling: bool | None = None
    allowThinWallCorners: bool | None = None
    nonOrthCurrentRelaxation: float | int | None = field(default=None, validator=_validate_relaxation)


@ffn_define
class ElectricalConductionOptions(_PotentialReference):
    """
    The optional `electricalConduction` sub-dictionary of
    `system/<region>/fvSolution`. Entries left to `None` are not written; if
    no entry is set, the sub-dictionary is not written.

    Options
    -------
    tightPotentialCoupling : bool
        Also solve the potential in the further sweeps of a region-coupling
        loop; its residual then counts in the loop residual (solver default
        `false`). To iterate the electric coupling with the fluid within a
        time step, set it in both regions: here and in the `MHDOptions` of
        the fluid. Without it, the wall potential is solved once per time
        step, in the first sweep (with a relaxed coupled patch, the fluid
        solver warns).
    PotRefCell : int
        Label of the reference cell (or `PotRefPoint`): only for an isolated
        wall, whose potential no condition fixes.
    PotRefPoint : list[float]
        Point (x y z) [m] in the reference cell (or `PotRefCell`).
    PotRefValue : float | int
        Potential in the reference cell [V].
    """
    tightPotentialCoupling: bool | None = None


def _default_mhd_pimple_options() -> PimpleOptions:
    """
    PIMPLE controls of onePhaseMHD: the standard OpenFOAM ones, with
    `solveEnergy false` (the solver default) and the pressure reference
    `pRefCell 0`, `pRefValue 0`. OpenFOAM needs the reference, and then
    requires both entries, when no condition fixes the level of p_rgh (a
    closed or periodic duct); otherwise it is not used. The options that only
    the onePhase solver reads are not written, nor is `pMin`, a pressure
    limit.
    """
    options = PimpleOptions(
        nCorrectors=2,
        nOuterCorrectors=2,
        nNonOrthogonalCorrectors=0,
        solveEnergy=False,
        pRefCell=0,
        pRefValue=0,
    )
    options.minNOuterCorrectors = None
    options.solveFluidMechanics = None
    options.momentumMode = None
    options.correctUntilConvergence = None
    options.porousInterfaceSharpness = None
    options.minMagU = None
    options.pMin = None
    return options


#==============================================================================*
# onePhaseMHD

@define(
    slots=True,
    on_setattr=[attr.setters.convert, attr.setters.validate, call_method_on_change("propagate_region", "region")],
    field_transformer=auto_type_validator,
    repr=False,
)
class OnePhaseMHD(ThermalHydraulicsSolver):
    """
    Region solver ``onePhaseMHD``: inductionless magnetohydrodynamic flow of a
    liquid metal in an imposed, static magnetic field B0 (low magnetic
    Reynolds number), with buoyancy and Joule heating. PIMPLE algorithm in
    the p_rgh formulation, with any fluidThermo model; the electric
    potential `Pot` follows from charge conservation, with a
    current-conservative scheme.

    Fields (in `fields`): `p_rgh`, `U`, `p`, `T`, `Pot`
    (:class:`foamForNuclear.fields.Pot`) and `B0`
    (:class:`foamForNuclear.fields.B0`); `rho`, `phi` and `JnonOrth` are read
    if present.

    Parameters
    ----------
    region : str
        Name of the region.
    mesh : Mesh
        Mesh of the region.
    thermophysicalProperties : BaseThermophysicalProperty
        Thermophysical model of the fluid (e.g.
        :class:`foamForNuclear.thermo.LiquidPolynomial`). Required.
    turbulenceProperties : TurbulenceProperties
        Turbulence model (default laminar).
    sigma : SigmaModel
        Electrical conductivity of the fluid (`sigmaProperties`). Required.
    mhdOptions : MHDOptions
        The `onePhaseMHD` sub-dictionary of fvSolution (optional).
    pimpleOptions : PimpleOptions
        PIMPLE controls. By default: 2 outer and 2 pressure correctors,
        `solveEnergy false`, and the pressure reference `pRefCell 0`,
        `pRefValue 0` (used only if no condition fixes the level of p_rgh);
        the onePhase-only options and `pMin` are not written. Change the
        entries of this default object, e.g.
        ``fluid.pimpleOptions.nCorrectors = 4``; do not assign a new
        `PimpleOptions()`, which carries the defaults of the onePhase solver:
        `pRefValue 1e5`, `pMin 1e4` (a pressure limit) and
        `solveEnergy true`. The export warns if `pRefValue` is not 0: at a
        level of 1e5 Pa, the p_rgh solves of a duct flow can stall at the
        iteration limit of GAMG (user guide, MHD case set-up). The pressure
        controls are set here, not through the attributes `pMin`, `pRefCell`
        and `pRefValue` inherited from ThermalHydraulicsSolver, which no
        solver writes.
    g : list[float]
        Gravitational acceleration [m/s^2] (default `[0, 0, -9.81]`).
    fvOptions : FvOptions
        Finite-volume options, e.g. a
        :class:`foamForNuclear.fvOptions.MeanVelocityForce` to drive a
        periodic duct.

    Notes
    -----
    - The walls of the region are, for the potential: insulating
      (`ZeroGradient`), perfectly conducting (`FixedValue`), thin conducting
      walls (:class:`foamForNuclear.boundaryConditions.ThinConductiveWall`),
      Hartmann walls with an unresolved layer
      (:class:`foamForNuclear.boundaryConditions.IntegralHartmann`), or
      conducting regions solved by :class:`ElectricalConduction`
      (:class:`foamForNuclear.boundaryConditions.ElectricallyCoupledMixed`).
    - The time-step limit `maxMagneticDampingNumber` is an entry of the
      controlDict (:class:`foamForNuclear.control.ControlDictFfn`), used with
      `adjustTimeStep`.
    - Reference: I. Morozov, Magnetohydrodynamic solver development for
      liquid metal fusion blanket simulation in foamForNuclear, MSc thesis,
      ETH Zürich, 2026.
    """
    solver: str = field(default="onePhaseMHD", init=False, on_setattr=attr.setters.frozen)
    thermophysicalProperties: BaseThermophysicalProperty | None = None
    turbulenceProperties: TurbulenceProperties = field(factory=TurbulenceProperties)
    sigma: SigmaModel | None = None
    mhdOptions: MHDOptions = field(factory=MHDOptions)
    pimpleOptions: PimpleOptions = field(factory=_default_mhd_pimple_options)

    def set_fvSolution_default(self):
        """
        Default linear solvers: GAMG for p_rgh, PCG for the potential (the
        final ones to relTol 0), and relaxation factors 0.7 (U) and 0.3
        (p_rgh).
        """
        self.fvSolution = fvSolution()

        self.fvSolution.solvers["p_rgh"] = fvSolutionSolver(
            solver="GAMG", smoother="DIC", tolerance=1e-8, relTol=0.01)
        self.fvSolution.solvers["p_rghFinal"] = fvSolutionSolver(
            solver="GAMG", smoother="DIC", tolerance=1e-8, relTol=0)
        self.fvSolution.solvers["Pot"] = fvSolutionSolver(
            solver="PCG", preconditioner="DIC", tolerance=1e-10, relTol=1e-3)
        self.fvSolution.solvers["PotFinal"] = fvSolutionSolver(
            solver="PCG", preconditioner="DIC", tolerance=1e-10, relTol=0)
        self.fvSolution.solvers['"rho.*"'] = fvSolutionSolver(
            solver="GAMG", smoother="DIC", tolerance=1e-5, relTol=0)
        self.fvSolution.solvers['"U.*"'] = fvSolutionSolver(
            solver="smoothSolver", smoother="symGaussSeidel", tolerance=1e-8, relTol=0)
        self.fvSolution.solvers['"h.*"'] = fvSolutionSolver(
            solver="smoothSolver", smoother="symGaussSeidel", tolerance=1e-8, relTol=0)

        self.fvSolution.add_relaxation_on_equation('"U|UFinal"', 0.7)
        self.fvSolution.add_relaxation_on_field('"p_rgh|p_rghFinal"', 0.3)

    def set_fvSchemes_default(self):
        """
        Default schemes: Euler in time, upwind convection, corrected
        Laplacians; cubic interpolation of the surface Laplacian of the
        potential, read by the thin-wall conditions.
        """
        self.fvSchemes = fvSchemes()

        self.fvSchemes.ddtSchemes['default'] = 'Euler'
        self.fvSchemes.gradSchemes['default'] = 'Gauss linear'
        self.fvSchemes.divSchemes['default'] = 'none'
        self.fvSchemes.divSchemes['div(phi,U)'] = 'Gauss upwind'
        self.fvSchemes.divSchemes['div(((rho*nuEff)*dev2(T(grad(U)))))'] = 'Gauss linear'
        self.fvSchemes.divSchemes['div(phi,K)'] = 'Gauss upwind'
        self.fvSchemes.divSchemes['div(phi,h)'] = 'Gauss upwind'
        self.fvSchemes.laplacianSchemes['default'] = 'Gauss linear corrected'
        self.fvSchemes.interpolationSchemes['default'] = 'linear'
        self.fvSchemes.interpolationSchemes['interpolate(laplacian(Pot))'] = 'cubic'
        self.fvSchemes.snGradSchemes['default'] = 'corrected'

    def get_required_fields(self) -> list[str]:
        """Fields read at start-up ("MUST_READ")."""
        return ["p_rgh", "U", "p", "T", "Pot", "B0"]

    def get_default_fields(self) -> list[str]:
        """Fields read if present ("READ_IF_PRESENT"), with the required ones."""
        return self.get_required_fields() + ["rho", "phi", "JnonOrth"]

    def propagate_region(self, new_value: str | None = None) -> None:
        super().propagate_region(new_value)
        if new_value is None:
            new_value = self.region
        _propagate_region_to(self, new_value, "sigma", "fvOptions")

    def export_to_openfoam(self):
        if (self.thermophysicalProperties is None):
            raise ValueError(
                f"OnePhaseMHD (region '{self.region}'): set thermophysicalProperties")
        if (self.sigma is None):
            raise ValueError(
                f"OnePhaseMHD (region '{self.region}'): set sigma (SigmaModel), "
                "the electrical conductivity of the fluid")
        self.mhdOptions.check()
        pRefValue = getattr(self.pimpleOptions, "pRefValue", None)
        if (pRefValue is not None and pRefValue != 0):
            warnings.warn(
                f"OnePhaseMHD (region '{self.region}'): PIMPLE pRefValue is "
                f"{pRefValue}, not 0. If no condition fixes the level of p_rgh "
                "(a closed or periodic duct), the p_rgh solves can stall at the "
                "iteration limit of GAMG at a level of 1e5 Pa (user guide, MHD "
                "case set-up, 'Pressure level'); with a density that does not "
                "depend on the pressure, use pRefValue 0. A new PimpleOptions() "
                "carries the onePhase defaults (pRefValue 1e5, pMin 1e4, "
                "solveEnergy true): change the default pimpleOptions instead.",
                stacklevel=2)

        self.create_folders()

        self.turbulenceProperties.region = self.region
        self.turbulenceProperties.export_to_openfoam()

        self.thermophysicalProperties.region = self.region
        self.thermophysicalProperties.export_to_openfoam()

        self.export_g_to_openfoam()

        self.sigma.region = self.region
        self.sigma.export_to_openfoam()

        self.fvSolution.extraDict['PIMPLE'] = self.pimpleOptions
        if (self.mhdOptions.is_empty):
            self.fvSolution.extraDict.pop('onePhaseMHD', None)
        else:
            self.fvSolution.extraDict['onePhaseMHD'] = self.mhdOptions

        return super().export_to_openfoam()


#==============================================================================*
# electricalConduction

@define(
    slots=True,
    on_setattr=[attr.setters.convert, attr.setters.validate, call_method_on_change("propagate_region", "region")],
    field_transformer=auto_type_validator,
    repr=False,
)
class ElectricalConduction(Solver):
    """
    Region solver ``electricalConduction``: charge conservation,
    laplacian(sigma, Pot) = 0, in an electrically conducting solid region
    (e.g. the wall of a liquid-metal duct), coupled to a ``onePhaseMHD``
    region through :class:`foamForNuclear.boundaryConditions.ElectricallyCoupledMixed`
    conditions on the potential. The heat conduction of a wall, if needed,
    is solved by a second region on the same mesh with ``extendedThermoMechanics``
    (:class:`foamForNuclear.solvers.offbeat.Offbeat`).

    Fields (in `fields`): `Pot` (:class:`foamForNuclear.fields.Pot`); `T` if
    sigma depends on the temperature and it is not uniform (see below); `B0`
    with `lorentzForce`.

    Electrical conductivity, `sigma` (:class:`SigmaModel`), in one of three
    ways:

    - constant: only a_0 is not zero; no temperature is needed;
    - at a uniform temperature: `uniformT` [K];
    - from a temperature field: give a `T` field (initial values: the
      solver reads it at start-up) and map it from a thermal region with the
      same mesh, e.g.
      ``coupling.add_field_transfer(thermal, wall, "T", "T", mapMethod="mapNearest")``.
      sigma is updated from `T` before each potential solve.

    Parameters
    ----------
    region : str
        Name of the region.
    mesh : Mesh
        Mesh of the region.
    sigma : SigmaModel
        Electrical conductivity of the wall (`sigmaProperties`). Required.
    uniformT : float | int
        Uniform temperature [K] at which sigma(T) is evaluated, if the region
        has no `T` field (written in `sigmaProperties`).
    jouleHeating : bool
        Also compute the Joule heating |J|^2/sigma [W/m^3], field
        `jouleHeating`, e.g. to map it to a thermal region (default `None`:
        not written, solver default false).
    lorentzForce : bool
        Also compute J x B0 [N/m^3], field `lorentzForce`; needs a `B0` field
        (default `None`: not written, solver default false).
    options : ElectricalConductionOptions
        The `electricalConduction` sub-dictionary of fvSolution (optional).

    Notes
    -----
    Only an isolated wall needs a reference level of the potential
    (`PotRefCell` or `PotRefPoint`, and `PotRefValue`, in `options`): a
    coupled wall takes the level from its neighbour.
    """
    solver: str = field(default="electricalConduction", init=False, on_setattr=attr.setters.frozen)
    sigma: SigmaModel | None = None
    uniformT: float | int | None = field(default=None, validator=_validate_positive)
    jouleHeating: bool | None = None
    lorentzForce: bool | None = None
    options: ElectricalConductionOptions = field(factory=ElectricalConductionOptions)
    isSetFvSolutionToDefault: bool = True
    isSetFvSchemesToDefault: bool = True

    def __attrs_post_init__(self):
        if self.isSetFvSolutionToDefault:
            self.set_fvSolution_default()
        if self.isSetFvSchemesToDefault:
            self.set_fvSchemes_default()

        super().__attrs_post_init__()

    def set_fvSolution_default(self):
        """Default linear solver of the potential: PCG to 1e-12, relTol 0."""
        self.fvSolution = fvSolution()
        self.fvSolution.solvers["Pot"] = fvSolutionSolver(
            solver="PCG", preconditioner="DIC", tolerance=1e-12, relTol=0)

    def set_fvSchemes_default(self):
        """Default schemes: steady state, corrected Laplacian."""
        self.fvSchemes = fvSchemes()
        self.fvSchemes.ddtSchemes['default'] = 'steadyState'
        self.fvSchemes.gradSchemes['default'] = 'Gauss linear'
        self.fvSchemes.divSchemes['default'] = 'none'
        self.fvSchemes.laplacianSchemes['default'] = 'Gauss linear corrected'
        self.fvSchemes.interpolationSchemes['default'] = 'linear'
        self.fvSchemes.snGradSchemes['default'] = 'corrected'

    def get_required_fields(self) -> list[str]:
        """Fields read at start-up ("MUST_READ")."""
        fields = ["Pot"]
        if (self.lorentzForce):
            fields += ["B0"]
        return fields

    def get_default_fields(self) -> list[str]:
        """Fields read if present ("READ_IF_PRESENT"), with the required ones."""
        return self.get_required_fields() + ["T"]

    def propagate_region(self, new_value: str | None = None) -> None:
        super().propagate_region(new_value)
        if new_value is None:
            new_value = self.region
        _propagate_region_to(self, new_value, "sigma")

    def _field_names(self) -> set[str]:
        return {fld.name for fld in self.fields}

    def check(self) -> None:
        """
        Stop on the inputs that would stop the solver at start-up: a
        sigma(T) without a temperature, `lorentzForce` without `B0`.
        """
        if (self.sigma is None):
            raise ValueError(
                f"ElectricalConduction (region '{self.region}'): set sigma (SigmaModel)")
        names = self._field_names()
        if (self.sigma.is_temperature_dependent
                and "T" not in names and self.uniformT is None):
            raise ValueError(
                f"ElectricalConduction (region '{self.region}'): sigma depends on T, "
                "but the region has no T field and no uniformT. Give uniformT [K], "
                "or a T field (initial values, read at start-up), e.g. mapped "
                "at every step from a thermal region on the same mesh "
                "(Coupling.add_field_transfer(..., mapMethod='mapNearest'))")
        if (self.lorentzForce and "B0" not in names):
            raise ValueError(
                f"ElectricalConduction (region '{self.region}'): lorentzForce "
                "needs a B0 field in the region")
        self.options.check()

    def export_to_openfoam(self):
        self.check()

        self.create_folders()

        extraEntries = {}
        if (self.uniformT is not None):
            extraEntries["uniformT"] = self.uniformT
        if (self.jouleHeating is not None):
            extraEntries["jouleHeating"] = self.jouleHeating
        if (self.lorentzForce is not None):
            extraEntries["lorentzForce"] = self.lorentzForce
        self.sigma.region = self.region
        self.sigma.export_to_openfoam(extraEntries=extraEntries)

        if (self.options.is_empty):
            self.fvSolution.extraDict.pop('electricalConduction', None)
        else:
            self.fvSolution.extraDict['electricalConduction'] = self.options

        return super().export_to_openfoam()
