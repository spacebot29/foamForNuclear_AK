from __future__ import annotations

from foamForNuclear.offbeat_lib import (
    materials, thermal_solver, mechanics_solver, neutronics_solver, burnup,
    fgr, gap_gas, fast_flux, heat_source, corrosion, slice_mapper,
    ElementTransportSolver, rheology, GlobalOptions, ThermoMechanicsCouplingOptions,
    StressAnalysis
)

from foamForNuclear.checkvalue import check_type
from foamForNuclear.common import *
from foamForNuclear.numerics import fvSchemes
from foamForNuclear.numerics import fvSolution, fvSolutionSolver
from foamForNuclear.mesh import Mesh
from foamForNuclear.fields import GapGas
from .._solvers import Solver
from foamForNuclear.timeFolder import TimeFolder

import attrs as attr
from attrs import define, field
from foamForNuclear._attrs_tools import auto_type_validator

from io import StringIO

import foamlib

# Mechanics solvers that solve for the incremental displacement DD
_INCREMENTAL_MECHANICS_SOLVERS = ("largeStrainUpdLag", "smallStrainIncrementalUpdated")

def _register_transport_fvSolution(inst, value):
    """Add the fvSolution entries of the element transport fields when the
    solver is assigned: N_.* for FpDiffusion, Css and Cpp for HNGD."""
    from foamForNuclear.offbeat_lib.element_transport.models import FpDiffusion
    from foamForNuclear.offbeat_lib.element_transport.hydrogen_models import HNGD
    from copy import copy
    if not isinstance(value, (FpDiffusion, HNGD)):
        return
    try:
        fvSol = inst.fvSolution
    except AttributeError:
        return  # fvSolution not yet initialised (constructor path; __attrs_post_init__ handles it)
    if fvSol is None:
        return

    if isinstance(value, FpDiffusion) and "N_.*" not in fvSol.solvers:
        # Fully converged linear solve, no relaxation: the transport equation is
        # linear in N and the release is accounted from the converged field
        fvSol.solvers["N_.*"] = copy(fvSol.solvers["T"])
        fvSol.solvers["N_.*"].relTol = 0
        fvSol.solvers["N_.*"].tolerance = 1e-14

    # Css is asymmetric (Soret flux); Cpp only has a diagonal
    if isinstance(value, HNGD):
        if "Css" not in fvSol.solvers:
            fvSol.solvers["Css"] = fvSolutionSolver(
                solver="PBiCGStab", preconditioner="DILU", tolerance=1e-8,
                relTol=0, minIter=1)
        if "Cpp" not in fvSol.solvers:
            fvSol.solvers["Cpp"] = fvSolutionSolver(
                solver="PCG", preconditioner="DIC", tolerance=1e-8,
                relTol=0, minIter=1)


def _validate_write_fields(inst, attribute, value) -> None:
    """writeFields: None, or a non-empty list of field names/regexes."""
    if value is None:
        return
    if isinstance(value, (str, bool)) or not isinstance(value, (list, tuple)):
        raise TypeError(
            "writeFields must be a list of field names (regular expressions "
            f"allowed), e.g. ['T', 'Q'], not {value!r}")
    if len(value) == 0:
        raise ValueError(
            "writeFields: an empty list would write no field of the region "
            "(and stop restarts); give the fields to write, or None to write all")
    for name in value:
        if not isinstance(name, str) or name == "":
            raise TypeError(f"writeFields: field names must be strings, got {name!r}")


# Characters that make a name look like a regular expression: such a name is
# written quoted, which OpenFOAM reads as a regular expression. "." and
# parentheses are not among them: field names such as T.fuel and grad(T) are
# written as words, which OpenFOAM reads literally.
_REGEX_CHARACTERS = set('*+?|[]{}^$\\') | set(' \t')


def _foam_word_or_regex(name: str) -> str:
    """
    A field name of writeFields: quoted (a regular expression) if the user
    quoted it or if it looks like a regular expression, else written as is
    (a literal name).
    """
    if name.startswith('"') and name.endswith('"'):
        return name
    if any(ch in _REGEX_CHARACTERS for ch in name):
        return f'"{name}"'
    return name


#==============================================================================*
# OFFBEAT Main Solver


@define(
    slots=True,
    on_setattr=[attr.setters.convert, attr.setters.validate],
    field_transformer=auto_type_validator,
    repr=False
)
class Offbeat(Solver):
    """
    OFFBEAT solver parameter object.

    More info: https://gitlab.com/foam-for-nuclear/offbeat/-/tree/develop?ref_type=heads

    Parameters
    ----------
    region : str
        Name of the Offbeat region
    solver : str {"offbeat", "extendedThermoMechanics"}
        Offbeat solver name. If use in GeN-Foam, please use
        `extendedThermoMechanics`.
    thermalSolver : ThermalSolver

    mechanicsSolver : MechanicsSolver

    neutronicsSolver : NeutronicsSolver

    elementTransportSolver : ElementTransportSolver

    materials : list[materials.Material]

    rheology : Rheology

    heatSource : HeatSource
        (default `Constant`).
    burnup : Burnup

    fastFlux : FastFlux

    corrosion : dict[str, corrosion.CorrosionModel]
        Corrosion model per patch, e.g.
        `{"cladOuter": corrosion.OxideLayer(kinetics="EpriKwuCe")}`;
        None (default) for no corrosion.

    gapGasModel : GapGasModel

    fissionGasRelease : FissionGasRelease

    sliceMapper : SliceMapper
        (default `AutoAxialSlices`).
    globalOptions: GlobalOptions

    couplingOptions: ThermoMechanicsCouplingOptions

    writeFields : list[str]
        Fields that the region writes at the write times, the entry
        `writeFields` of the OFFBEAT dictionary of the region (`solverDict`,
        or `thermoMechanicalProperties` for `extendedThermoMechanics`), e.g.
        `["T", "Q", "sigma.*"]`. A name that looks like a regular expression
        (it holds one of ``* + ? | [ ] { } ^ $``, a backslash or a blank) is
        written quoted, i.e. as a regular expression; other names are
        written as words, which OpenFOAM reads literally (`T.fuel`,
        `grad(T)`). Quote a name yourself (`'"T.*"'`) to force a regular
        expression; a literal name with one of those characters can be
        selected only by a regular expression that matches it.
        Default `None`: every field is written. A restart reads its state from
        the written fields: keep in the list what the physics of the region
        needs (e.g. `T` and `Q` for a thermal wall with a constant heat
        source).

    removeBaffles : bool
        Default `False`
    timeFolder : TimeFolder
        Object representing the time folder.
    mesh : Mesh
        Mesh object
    isMeshDeformation : bool
        Flag to allow mesh deformation based on a displacement field
        (default `False`).
    displacementFieldName : str
        Name of the displacement field (default `disp`).
    isSetFvSolutionToDefault : bool
        Flag to set fvSolution with default parameters (default `True`).
    isSetFvSchemesToDefault : bool
        Flag to set fvSchemes with default parameters (default `True`).

    Attributes
    ----------
    couplingOptions : ThermoMechanicsCouplingOptions
    globalOptions : GlobalOptions
    thermalSolver : ThermalSolver
    mechanicsSolver : MechanicsSolver
    neutronicsSolver : NeutronicsSolver
    elementTransportSolver : ElementTransportSolver
    rheology: Rheology
    fissionGasRelease : FissionGasRelease
    gapGasModel : GapGasModel
    heatSource : HeatSource
    fastFlux : FastFlux
    corrosion : dict[str, corrosion.CorrosionModel]
    burnup : Burnup
    sliceMapper : SliceMapper
    materials : OpenFOAMListDict
    stressAnalysis : StressAnalysis
    """

    solver: str = "extendedThermoMechanics"
    region: str = ""
    thermalSolver: thermal_solver.ThermalSolver | None = None
    mechanicsSolver: mechanics_solver.MechanicsSolver | None = None
    neutronicsSolver: neutronics_solver.NeutronicsSolver | None = None
    elementTransportSolver: ElementTransportSolver | None = field(
        default=None,
        on_setattr=attr.setters.pipe(
            attr.setters.convert,
            attr.setters.validate,
            lambda inst, attrib, value: _register_transport_fvSolution(inst, value) or value,
        ),
    )
    materials: list[materials.Material] = field(factory=list)
    rheology: rheology.Rheology | None = None
    heatSource: heat_source.HeatSource | None = field(factory=heat_source.Constant)
    burnup: burnup.Burnup | None = None
    fastFlux: fast_flux.FastFlux | None = None
    corrosion: dict[str, corrosion.CorrosionModel] | None = field(
        default=None,
        converter=corrosion.models._to_patch_dict,
        validator=attr.validators.optional(attr.validators.instance_of(dict)),
    )
    gapGasModel: gap_gas.GapGasModel | None = None
    fissionGasRelease: fgr.FissionGasRelease | None = None
    sliceMapper: slice_mapper.SliceMapper | None = field(factory=slice_mapper.AutoAxialSlices)
    globalOptions: GlobalOptions | None = field(factory=GlobalOptions)
    couplingOptions: ThermoMechanicsCouplingOptions | None = None
    removeBaffles: bool = False
    timeFolder: TimeFolder | None = None
    mesh: Mesh | None = None
    isMeshDeformation: bool = False
    displacementFieldName: str = "disp"
    isSetFvSolutionToDefault: bool = True
    isSetFvSchemesToDefault: bool = True

    stressAnalysis: StressAnalysis = field(factory=StressAnalysis)
    writeFields: list[str] | None = field(
        default=None,
        converter=lambda value: list(value) if isinstance(value, tuple) else value,
        validator=_validate_write_fields,
    )

    def __attrs_post_init__(self):
        if self.isSetFvSolutionToDefault:
            self.set_fvSolution_default()
        if self.isSetFvSchemesToDefault:
            self.set_fvSchemes_default()

        # Construction-time path: on_setattr fired before fvSolution existed
        _register_transport_fvSolution(self, self.elementTransportSolver)

        super().__attrs_post_init__()

    @property
    def is_offbeat_solver(self) -> bool:
        return(self.solver == "offbeat")


    @property
    def is_extended_thermomechanics_solver(self) -> bool:
        return(self.solver == "extendedThermoMechanics")


    def add_material(self, material: materials.Material | list[materials.Material]):
        material_list = []
        if not isinstance(material, list):
            material_list.append(material)
        else:
            material_list = material

        for mat in material_list:
            check_type("material", mat, materials.Material)
            self.materials.append(mat)


    def set_fvSolution_default(self):
        self.fvSolution = fvSolution()
        self.fvSolution.solvers["D"] = fvSolutionSolver(
            solver="PCG",
            preconditioner="FDIC",
            tolerance=1e-10,
            relTol=0.1,
        )
        self.fvSolution.solvers["T"] = copy(self.fvSolution.solvers["D"])
        self.fvSolution.solvers["neutronFlux0"] = copy(self.fvSolution.solvers["D"])

        # Used only for GeN-Foam
        self.fvSolution.solvers["porosity"] = fvSolutionSolver(
            solver="PBiCG",
            smoother="GaussSeidel",
            preconditioner="DILU",
            tolerance=1e-10,
            relTol=1e-2,
        )
        self.fvSolution.solvers["fuelDisp"] = fvSolutionSolver(
            solver="PBiCG",
            preconditioner="DILU",
            tolerance=1e-5,
            relTol=1e-2,
        )
        self.fvSolution.solvers["CRDisp"] = copy(self.fvSolution.solvers["fuelDisp"])

        self.stressAnalysis.nCorrectors = dict({"default": 1})
        self.stressAnalysis.maxOuterIter = 1000
        self.stressAnalysis.referencePairs = []
        self.stressAnalysis.D = List([1e-6, 1, 1e-6])
        self.stressAnalysis.T = 1e-6
        self.stressAnalysis.neutronFlux0 = 1e-6
        self.stressAnalysis.useRelResD = False
        self.stressAnalysis.useRelResT = False
        # self.stressAnalysis.relD = 1e-5
        # self.stressAnalysis.relT = 1e-5
        self.stressAnalysis.absErrD = 1e-9
        self.stressAnalysis.absErrT = 1e-4

        self.add_relaxation_on_field('D', 0.9)
        self.add_relaxation_on_field('T', 0.9)


    def set_fvSchemes_default(self):
        self.fvSchemes = fvSchemes()

        self.fvSchemes.d2dt2Schemes['default'] = 'Euler'
        self.fvSchemes.ddtSchemes['default'] = 'Euler'

        self.fvSchemes.gradSchemes['default'] = 'leastSquaresImplicitContact'

        self.fvSchemes.divSchemes['default'] = 'Gauss linear'
        for scheme in [
            'div(flux,P)', 'div(fuelDisp)', 'div(CRDisp)'
        ]:
            self.fvSchemes.divSchemes[scheme] = 'Gauss upwind'

        self.fvSchemes.laplacianSchemes['default'] = 'Gauss linear corrected'

        self.fvSchemes.interpolationSchemes['default'] = 'linear'

        self.fvSchemes.snGradSchemes['default'] = 'uncorrected'

        self.fvSchemes.fluxRequired['default'] = 'false'
        self.fvSchemes.fluxRequired['D'] = None
        self.fvSchemes.fluxRequired['T'] = None


    def get_required_fields(self) -> list[str]:
        """
        Return a list of required fields depending on the solver selected.
        They are labeled "MUST_READ"
        """
        solverFields = ["T"]
        if (self.mechanicsSolver is not None and
            self.mechanicsSolver.TYPE != "fromLatestTime" and
            self.mechanicsSolver.TYPE != "constant"):
            solverFields += [self.displacement_field_name]
        if (self.is_offbeat_solver):
            solverFields += []
        if (self.is_extended_thermomechanics_solver):
            if (self.couplingOptions.correctDispForNeutro):
                solverFields += ["fuelDisp", "CRDisp"]

        return(solverFields)


    def get_default_fields(self) -> list[str]:
        """
        Return a list of default fields that can be used as input depending on
        the solver selected. They are labeled "READ_IF_PRESENT"
        """
        common = []
        solverSpecific = []

        if (self.is_offbeat_solver):
            solverSpecific = []
        elif (self.is_extended_thermomechanics_solver):
            solverSpecific = []

        return(self.get_required_fields() + solverSpecific + common)


    def import_materials_from_openfoam(
        self,
        path: str = "./"
    ) -> None:
        """
        Read materials from constant/solverDict and populate self.materials.

        Parameters
        ----------
        caseFolder : str
            Root case folder (where 'constant' lives).
        solverDictName : str
            Name of the solverDict file inside 'constant'.
        """
        # 1) open constant/solverDict with foamlib
        foam_file = foamlib.FoamFile(f"{path}/constant/solverDict")

        # foam_data should be dict-like: foam_data["materials"] → SubDict
        if "materials" not in foam_file:
            raise RuntimeError(
                f"'materials' sub-dictionary not found in {path}/constant/solverDict"
            )

        materials_dict = foam_file["materials"]

        # 2) loop over materials in the FOAM dict
        for mat_name, mat_subdict in materials_dict.items():
            # mat_name = e.g. "fuel", "cladding"
            if "type" not in mat_subdict:
                raise RuntimeError(
                    f"Material '{mat_name}' in {path}/constant/solverDict has no 'type' entry"
                )

            # 3) instantiate material; passing name helps both Python and import_from_openfoam
            mat_obj = materials.Material.import_from_openfoam(f"{path}/constant/solverDict", "materials", f"{mat_name}")
            mat_obj.name = mat_name

            # 4) add to solver
            self.add_material(mat_obj)


    def import_from_openfoam(self, path: str ='./'):
        # Import physiscs modules
        self.globalOptions = GlobalOptions.import_from_openfoam(
            f"{path}/constant/solverDict", "globalOptions")
        self.thermalSolver = thermal_solver.ThermalSolver.import_from_openfoam(
            f"{path}/constant/solverDict", "thermalSolver")
        self.mechanicsSolver = mechanics_solver.MechanicsSolver.import_from_openfoam(
            f"{path}/constant/solverDict", "mechanicsSolver")
        self.neutronicsSolver = neutronics_solver.NeutronicsSolver.import_from_openfoam(
            f"{path}/constant/solverDict", "neutronicsSolver")
        self.elementTransportSolver = ElementTransportSolver.import_from_openfoam(
            f"{path}/constant/solverDict", "elementTransport")
        self.gapGasModel = gap_gas.GapGasModel.import_from_openfoam(
            f"{path}/constant/solverDict", "gapGas")
        with foamlib.FoamFile(f"{path}/constant/solverDict") as foam_file:
            self.corrosion = corrosion.from_mapping(
                foam_file.get("corrosion"))
        self.heatSource = heat_source.HeatSource.import_from_openfoam(
            f"{path}/constant/solverDict", "heatSource")
        self.fast_flux = fast_flux.FastFlux.import_from_openfoam(
            f"{path}/constant/solverDict", "fastFlux")
        self.burnup = burnup.Burnup.import_from_openfoam(
            f"{path}/constant/solverDict", "burnup")
        self.fissionGasRelease = fgr.FissionGasRelease.import_from_openfoam(
            f"{path}/constant/solverDict", "fissionGasRelease")
        self.sliceMapper = slice_mapper.SliceMapper.import_from_openfoam(
            f"{path}/constant/solverDict", "sliceMapper")
        self.rheology = rheology.Rheology.import_from_openfoam(
            f"{path}/constant/solverDict", "rheology")

        # Import materials
        self.import_materials_from_openfoam(path)

        # Import fvSchemes and fvSolution
        self.fvSchemes.import_from_openfoam()
        self.fvSolution.import_from_openfoam()

        # Import stressAnalayis (part of fvSolution)
        self.stressAnalysis = StressAnalysis.import_from_openfoam(
            f"{path}/system/fvSolution", "stressAnalysis")


    def export_properties_to_openfoam(self):
        # Pick filename
        # and everything we might write, in the order we want it to appear
        if self.is_offbeat_solver:
            filename = "solverDict"

            candidates = {
                "globalOptions":     self.globalOptions,
                "thermalSolver":     self.thermalSolver,
                "mechanicsSolver":   self.mechanicsSolver,
                "neutronicsSolver":  self.neutronicsSolver,
                "elementTransport":  self.elementTransportSolver,
                "corrosion":         self.corrosion,
                "rheology":          self.rheology,
                "fissionGasRelease": self.fissionGasRelease,
                "gapGas":            self.gapGasModel,
                "heatSource":        self.heatSource,
                "fastFlux":          self.fastFlux,
                "burnup":            self.burnup,
                "sliceMapper":       self.sliceMapper,
            }

        elif self.is_extended_thermomechanics_solver:
            filename = "thermoMechanicalProperties"

            candidates = {
                "couplingOptions":   self.couplingOptions,
                "globalOptions":     self.globalOptions,
                "thermalSolver":     self.thermalSolver,
                "mechanicsSolver":   self.mechanicsSolver,
                "heatSource":        self.heatSource,
                "sliceMapper":       self.sliceMapper,
            }

        else:
            raise ValueError("Unknown solver type")


        # Writer
        buf = StringIO()

        # Header
        buf.write(openfoamHeader)
        buf.write(openfoamFileHeader(filename))

        # Output selection (fieldWriteSelection)
        if (self.writeFields is not None):
            names = " ".join(_foam_word_or_regex(name) for name in self.writeFields)
            buf.write(f"writeFields     ({names});\n\n")

        # Dynamic blocks (skip empties, keep order)
        for key, val in candidates.items():
            if (val is not None and not val.is_empty):
                buf.write(f"{key}{val!r}\n")

        # Materials block
        materials_dict = OpenFOAMListDict(
            name="materials",
            expected_type=materials.Material,
            items=self.materials
        )
        buf.write(f"{materials_dict.__repr__(depth=0)}\n")

        # Footer
        buf.write(openfoamFooterLine)

        # Write file
        out_path = f"constant/{self.region}/{filename}"
        with open(out_path, "w", encoding="utf-8") as f:
            f.write(buf.getvalue())


    @property
    def displacement_field_name(self) -> str:
        """Displacement field solved by the mechanics solver: `DD` for the
        updated (incremental) solvers, `D` otherwise."""
        if (self.mechanicsSolver is not None and
            self.mechanicsSolver.TYPE in _INCREMENTAL_MECHANICS_SOLVERS):
            return "DD"
        return "D"


    def _set_displacement_numerics(self):
        """Move the default `D` numerics (linear solver, relaxation,
        fluxRequired, convergence tolerance) to `DD` for the updated solvers.
        Entries already set by the user for `DD` are kept."""
        if (self.displacement_field_name != "DD"):
            return

        if ("D" in self.fvSolution.solvers):
            solverD = self.fvSolution.solvers.pop("D")
            if ("DD" not in self.fvSolution.solvers):
                self.fvSolution.solvers["DD"] = solverD

        relaxFields = self.fvSolution.relaxationFactors["fields"]
        if ("D" in relaxFields):
            relaxD = relaxFields.pop("D")
            if ("DD" not in relaxFields):
                relaxFields["DD"] = relaxD

        if ("D" in self.fvSchemes.fluxRequired):
            self.fvSchemes.fluxRequired.pop("D")
            self.fvSchemes.fluxRequired["DD"] = None

        if (self.stressAnalysis.DD is None):
            self.stressAnalysis.DD = self.stressAnalysis.D


    def _set_gap_gas_species(self):
        """gapTRISO tracks CO: add it to the gapGas mass fractions if missing."""
        if (not isinstance(self.gapGasModel, gap_gas.TRISO)):
            return

        for fld in self.fields:
            if (isinstance(fld, GapGas) and "CO" not in fld.massFractions):
                fld.massFractions["CO"] = 0


    def export_to_openfoam(self):
        self.create_folders()

        self._set_displacement_numerics()

        self._set_gap_gas_species()

        self.export_properties_to_openfoam()

        self.fvSolution.extraDict['stressAnalysis'] = self.stressAnalysis

        return super().export_to_openfoam()
