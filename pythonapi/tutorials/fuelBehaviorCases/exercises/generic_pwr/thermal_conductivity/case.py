# case.py
from pathlib import Path
import shutil

import foamlib
import foamForNuclear as ffn

CASE_ROOT = Path("cases/baseSweep")  # single reusable case folder
DEFAULT_T = 1000
DEFAULT_BU = 0.0

def build_model(
    T_value: float,
    Bu_value: float,
    case_name: str | None = None,
):
    """
    Build a minimal 1-cell unit cube case:
    - constant thermal solver
    - constant burnup solver
    - fixed T and Bu internal fields
    - probe at the center to extract k
    """
    # 1) Mesh: unit cube, 1 cell
    mesh = ffn.mesh.BlockMesh()    
    mesh.createCube(
        name="fuel",
        lowX=0, lowY=0, lowZ=0,
        highX=1, highY=1, highZ=1,
        nx=1, ny=1, nz=1,
        isAddBoundaryConditions=True
    )
    
    # 2) Fields
    T = ffn.fields.Temperature(internalField=T_value)
    Bu = ffn.fields.Burnup(internalField=Bu_value)

    # 3) Materials
    fuel = ffn.offbeat_lib.materials.UO2.preset_lwr(
        name="fuel",
        enrichment=0.045,
    )
    fuel.relocation = ffn.offbeat_lib.materials.behaviour.relocation.Relocation()
    fuel.densification = ffn.offbeat_lib.materials.behaviour.densification.Densification()
    fuel.swelling = ffn.offbeat_lib.materials.behaviour.swelling.Swelling()

    # 4) Solver
    solver = ffn.solvers.offbeat.OffbeatSolver(mesh=mesh)
    solver.thermalSolver    = ffn.offbeat_lib.offbeat_models.ThermalSolver()
    solver.sliceMapper      = ffn.offbeat_lib.offbeat_models.AutoAxialSliceMapper()
    solver.burnup           = ffn.offbeat_lib.offbeat_models.ConstantBurnup()

    solver.add_material(fuel)
    solver.stressAnalysis.maxOuterIter = 1000

    # 5) Settings + functions
    model = ffn.Model(settings=ffn.control.ControlDictOffbeat())
    model.add_solver(solver)
    model.add_field([T, Bu])

    settings = model.settings
    settings.application   = "offbeat"
    settings.endTime       = 1
    settings.deltaT        = 1
    settings.writeControl  = "timeStep"
    settings.writeInterval = 1
    settings.userTime      = "seconds"

    if case_name is not None:
        model.caseFolder = case_name

    # 6) FunctionObjects
    probe = ffn.functions.Probes(
        name="probeCenter",
        fields=["k"],  # extract the thermal conductivity field
        probeLocations=[ffn.Vector(0.5, 0.5, 0.5)],
        enabled=True,
    )

    model.add_function_object(probe)

    return model, mesh

def clean_case_runtime(case_name: Path):
    """Remove time directories and postProcessing, keep constant/ and system/."""
    # delete numeric time dirs (e.g. 0.5, 1, 2, 10)
    for p in case_name.iterdir():
        if p.is_dir():
            try:
                float(p.name)  # numeric?
                if p.name != "0":  # keep 0/ (we will edit its fields)
                    shutil.rmtree(p)
            except ValueError:
                pass

    pp = case_name / "postProcessing"
    if pp.exists():
        shutil.rmtree(pp)

def setup_base_case():
    model, mesh = build_model(T_value=DEFAULT_T, Bu_value=DEFAULT_BU, case_name=str(CASE_ROOT))
    ffn.allclean(model=model)            # only once
    model.export_to_openfoam()           # only once
    ffn.run_preprocessing(model=model)   # only once
    return model, mesh

def run_case(T_value: float, Bu_value: float, case_name: str | None = None):
    """Build, clean, run, and return model."""
    model, mesh = build_model(T_value=T_value, Bu_value=Bu_value,
                              case_name=case_name)
    
    ffn.allclean(model=model)
    model.export_to_openfoam()
    ffn.run_preprocessing(model=model)
    ffn.run(model=model)

    return model, mesh

def run_point(model: ffn.model.Model, T, Bu):
    case_name = Path(model.caseFolder) if hasattr(model, "caseFolder") else CASE_ROOT

    # clean runtime outputs, but keep mesh/dicts
    clean_case_runtime(case_name)

    # patch fields
    T_field = foamlib.FoamFieldFile(case_name / "0" / "T")
    T_field.internal_field = T
    
    Bu_field = foamlib.FoamFieldFile(case_name / "0" / "Bu")
    Bu_field.internal_field = Bu

    # run solver only
    ffn.run(model=model)

    # read probe
    probe = model.functions[0]  # probeCenter
    data, pts = probe.read_from_case(fieldName="k", startTime=0, caseFolder=str(case_name))
    return data[1][0]  # k at time=1

if __name__ == "__main__":
    # Example single test
    run_case(T_value=DEFAULT_T, Bu_value=DEFAULT_BU, case_name="test_1000K")