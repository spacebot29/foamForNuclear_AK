from __future__ import annotations

from foamForNuclear.offbeat_lib import *

from foamForNuclear.checkvalue import check_type
from foamForNuclear.common import *
from foamForNuclear.fvSchemes import fvSchemes
from foamForNuclear.fvSolution import fvSolution, fvSolutionSolver
from foamForNuclear.mesh.mesh import Mesh
from foamForNuclear.solver import Solver
from foamForNuclear.thermomechanicalMaterial.thermomechanicalMaterial import BaseThermomechanicalMaterial
from foamForNuclear.timeFolder import TimeFolder

import attrs as attr
from attrs import define, field
from foamForNuclear._attrs_tools import auto_type_validator

from io import StringIO

#==============================================================================*
# OFFBEAT Main Solver


@define(
    slots=True, 
    on_setattr=[attr.setters.convert, attr.setters.validate],
    field_transformer=auto_type_validator, 
    repr=False
)
class OffbeatSolver(Solver):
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

    materialProperties : str {"byZone"}
        Default "byZone"
    rheology : Rheology

    heatSource : HeatSource

    burnup : Burnup

    fastFlux : FastFlux

    corrosion : Corrosion

    gapGasModel : GapGasModel

    fissionGasRelease : FissionGasRelease

    sliceMapper : SliceMapper

    globalOptions: GlobalOptions

    couplingOptions: ThermoMechanicsCouplingOptions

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
    corrosion : Corrosion
    burnup : Burnup
    sliceMapper : SliceMapper
    materials : OpenFOAMListDict
    stressAnalysis : StressAnalysis
    """

    solver: str = "offbeat"
    region: str = ""
    thermalSolver: ThermalSolver = field(factory=ThermalSolver)
    mechanicsSolver: MechanicsSolver = field(factory=MechanicsSolver)
    neutronicsSolver: NeutronicsSolver= field(factory=NeutronicsSolver),
    elementTransportSolver: ElementTransportSolver = field(factory=ElementTransportSolver)
    materialProperties: str = "byZone"
    rheology: Rheology= field(factory=ByMaterialRheology)
    heatSource: HeatSource = field(factory=HeatSource)
    burnup: Burnup = field(factory=Burnup)
    fastFlux: FastFlux = field(factory=FastFlux)
    corrosion: Corrosion = field(factory=Corrosion)
    gapGasModel: GapGasModel = field(factory=FrapconGapGasModel)
    fissionGasRelease: FissionGasRelease = field(factory=FissionGasRelease)
    sliceMapper: SliceMapper = field(factory=AutoAxialSliceMapper)
    globalOptions: GlobalOptions = field(factory=GlobalOptions)
    couplingOptions: ThermoMechanicsCouplingOptions = field(factory=ThermoMechanicsCouplingOptions)
    removeBaffles: bool = False
    timeFolder: TimeFolder | None = None
    mesh: Mesh | None = None
    isMeshDeformation: bool = False
    displacementFieldName: str = "disp"
    isSetFvSolutionToDefault: bool = True
    isSetFvSchemesToDefault: bool = True

    materials: OpenFOAMListDict = field(
        default=attr.Factory(lambda self: OpenFOAMListDict(BaseThermomechanicalMaterial, "materials"), takes_self=True)) 
    stressAnalysis: StressAnalysis = field(factory=StressAnalysis)
    
    def __attrs_post_init__(self):
        if self.isSetFvSolutionToDefault:
            self.set_fvSolution_default()
        if self.isSetFvSchemesToDefault:
            self.set_fvSchemes_default()

        super().__init__(solver=self.solver, removeBaffles=self.removeBaffles, 
                         timeFolder=self.timeFolder, mesh=self.mesh, isMeshDeformation=self.isMeshDeformation,
                         displacementFieldName=self.displacementFieldName)

    @property
    def is_offbeat_solver(self) -> bool:
        return(self.solver == "offbeat")


    @property
    def is_extended_thermomechanics_solver(self) -> bool:
        return(self.solver == "extendedThermoMechanics")


    def add_material(self, material: BaseThermomechanicalMaterial):
        check_type("material", material, BaseThermomechanicalMaterial)
        self.materials.append(material)


    def set_fvSolution_default(self):
        self.fvSolution = fvSolution()

        self.fvSolution.solvers["porosity"] = fvSolutionSolver(
            solver="PBiCG",
            smoother="GaussSeidel",
            preconditioner="DILU",
            tolerance=1e-10,
            relTol=1e-2,
        )
        self.fvSolution.solvers["D"] = fvSolutionSolver(
            solver="PCG",
            preconditioner="FDIC",
            tolerance=1e-10,
            relTol=0.1,
        )
        self.fvSolution.solvers["T"] = copy(self.fvSolution.solvers["D"])
        self.fvSolution.solvers["neutronFlux0"] = copy(self.fvSolution.solvers["D"])

        self.fvSolution.solvers["fuelDisp"] = fvSolutionSolver(
            solver="PBiCG",
            preconditioner="DILU",
            tolerance=1e-5,
            relTol=1e-2,
        )
        self.fvSolution.solvers["CRDisp"] = copy(self.fvSolution.solvers["fuelDisp"])

        self.stressAnalysis.nCorrectors = 20
        self.stressAnalysis.maxOuterIter = 100
        self.stressAnalysis.referencePairs = []
        self.stressAnalysis.D = Vector(1e-5, 1, 1e-5)
        self.stressAnalysis.T = 1e-5
        self.stressAnalysis.relD = 1e-5
        self.stressAnalysis.relT = 1e-5

        self.add_relaxation_on_field('D', 0.7)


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

        self.fvSchemes.fluxRequired['default'] = False
        self.fvSchemes.fluxRequired['D'] = None
        self.fvSchemes.fluxRequired['T'] = None


    def get_required_fields(self) -> list[str]:
        """
        Return a list of required fields depending on the solver selected.
        They are labeled "MUST_READ"
        """
        solverFields = ["T"]
        if (self.mechanicsSolver.TYPE != "fromLatestTime"):
            solverFields += ["D"]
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


    def export_properties_to_openfoam(self):
        # pick filename
        if self.is_offbeat_solver:
            filename = "solverDict"
        elif self.is_extended_thermomechanics_solver:
            filename = "thermoMechanicalProperties"
        else:
            raise ValueError("Unknown solver type")

        # everything we might write, in the order we want it to appear
        candidates = {
            "globalOptions":           self.globalOptions,
            "thermalSolverOptions":    self.thermalSolver,
            "mechanicsSolverOptions":  self.mechanicsSolver,
            "neutronicsSolverOptions": self.neutronicsSolver,
            "elementTransportOptions": self.elementTransportSolver,
            "corrosionOptions":        self.corrosion,
            "rheologyOptions":         self.rheology,
            "fgrOptions":              self.fissionGasRelease,
            "gapGasOptions":           self.gapGasModel,
            "heatSourceOptions":       self.heatSource,
            "fastFluxOptions":         self.fastFlux,
            "burnupOptions":           self.burnup,
            "mapperOptions":           self.sliceMapper,
        }

        # writer
        buf = StringIO()

        # header
        buf.write(openfoamHeader)
        buf.write(openfoamFileHeader(filename))

        # fixed top-level parameters
        buf.write(addParameter("thermalSolver",   self.thermalSolver.TYPE))
        buf.write(addParameter("mechanicsSolver", self.mechanicsSolver.TYPE))
        if self.is_offbeat_solver:
            buf.write(addParameter("neutronicsSolver", self.neutronicsSolver.TYPE))
            buf.write(addParameter("elementTransport", self.elementTransportSolver.TYPE, isAddExtraLine=True))

        buf.write(addParameter("materialProperties", self.materialProperties))
        buf.write(addParameter("rheology", self.rheology.TYPE, isAddExtraLine=True))

        buf.write(addParameter("heatSource", self.heatSource.TYPE))
        buf.write(addParameter("burnup",    self.burnup.TYPE))
        buf.write(addParameter("fastFlux",  self.fastFlux.TYPE))
        buf.write(addParameter("gapGas",    self.gapGasModel.TYPE))
        buf.write(addParameter("fgr",       self.fissionGasRelease.TYPE))
        buf.write(addParameter("sliceMapper", self.sliceMapper.TYPE))
        buf.write(addParameter("corrosion",   self.corrosion.TYPE, isAddExtraLine=True))

        if self.is_extended_thermomechanics_solver:
            buf.write(f"couplingOptions{self.couplingOptions!r}\n")
            buf.write(f"globalOptions{self.globalOptions!r}\n")
            buf.write(f"thermalSolverOptions{self.thermalSolver!r}\n")
            buf.write(f"mechanicsSolverOptions{self.mechanicsSolver!r}\n")
        elif self.is_offbeat_solver:
            # dynamic blocks (skip empties, keep order)
            for key, val in candidates.items():
                if not (val.is_empty):
                    buf.write(f"{key}{val!r}\n")

        # materials block (assuming __repr__ renders full OpenFOAM block)
        buf.write(f"{self.materials!r}\n")

        # footer
        buf.write(openfoamFooterLine)

        # write file
        out_path = f"constant/{self.region}/{filename}"
        with open(out_path, "w", encoding="utf-8") as f:
            f.write(buf.getvalue())


    def export_to_openfoam(self):
        self.create_folders()

        self.export_properties_to_openfoam()

        self.fvSolution.extraDict['stressAnalysis'] = self.stressAnalysis

        return super().export_to_openfoam()
