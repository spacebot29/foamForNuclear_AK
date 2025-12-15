# case.py
import foamForNuclear as ffn

mm = 1e-3

fuel_length = 3000 * mm
plenum_length = 100 * mm

fuel_ri     = 0.0 * mm
fuel_ro     = 4.65 * mm

clad_ri     = 4.715 * mm
clad_ro     = 5.465 * mm

fuel_nr = 30
clad_nr = 10
slices  = 1

# default values (just for single-case runs)
DEFAULT_LHGR = 10e3       # W/m
DEFAULT_HGAP = 5e3        # W/m2K

time_pts_hrs = [0, 4000]


def build_model(lhgr: float = DEFAULT_LHGR,
                h_gap: float = DEFAULT_HGAP,
                case_name: str | None = None):
    # 1) Mesh
    rod_mesh = ffn.mesh.rod_1d(
        fuel_length=fuel_length,
        plenum_length=plenum_length,
        fuel_ri=fuel_ri,
        fuel_ro=fuel_ro,
        clad_ri=clad_ri,
        clad_ro=clad_ro,
        fuel_nr=fuel_nr,
        clad_nr=clad_nr,
        fuel_grading_nr=1,
        slices=slices,
    )

    # 2) Fields
    T = ffn.fields.Temperature(internalField=300)
    T.set_boundary_condition(
        ["fuelOuter","cladInner"], ffn.boundaryConditions.ResistiveGap(value=T.internalField, alpha=h_gap))
    T.set_boundary_condition(
        "cladOuter", ffn.boundaryConditions.FixedValue(value=600))

    # 3) Materials
    # uo2 = ffn.offbeat_lib.materials.UO2.preset_lwr(
    #     name="fuel",
    #     enrichment=0.046,
    # )
    uo2 = ffn.offbeat_lib.materials.Constant.preset(
        name="fuel", k=3
    )
    clad = ffn.offbeat_lib.materials.Constant.preset(
        name="cladding", k=21
    )

    # 4) Solver
    solver = ffn.solvers.offbeat.OffbeatSolver(mesh=rod_mesh)
    solver.thermalSolver    = ffn.offbeat_lib.offbeat_models.SolidConductionThermalSolver()
    solver.sliceMapper      = ffn.offbeat_lib.offbeat_models.AutoAxialSliceMapper()
    solver.burnup           = ffn.offbeat_lib.offbeat_models.FromPowerBurnup()

    solver.heatSource = ffn.offbeat_lib.offbeat_models.TimeDependentLhgrHeatSource(
        timePoints=time_pts_hrs,
        lhgr=[lhgr, lhgr],
        axialProfile=ffn.offbeat_lib.offbeat_models.FlatAxialProfileOffbeat(),
        radialProfile=ffn.offbeat_lib.offbeat_models.FlatRadialProfileOffbeat(),
        materials=("fuel",),
    )

    solver.add_material([uo2, clad])
    solver.stressAnalysis.maxOuterIter = 100

    # 5) Settings + functions
    model = ffn.Model(settings=ffn.control.ControlDictOffbeat())
    model.add_solver(solver)
    model.add_field(T)

    settings = model.settings
    settings.application   = "offbeat"
    settings.endTime       = 4000
    settings.deltaT        = 1000
    settings.writeControl  = "timeStep"
    settings.writeInterval = 1
    settings.userTime      = "hours"

    if case_name is not None:
        model.caseFolder = case_name

    # FunctionObjects
    fuelCenterline = ffn.functions.Probes(
        name="fuelCenterline",
        fields=["Bu", "T"],
        probeLocations=[ffn.Vector(0.0, 0.0, fuel_length / 2)],
        enabled=True,
    )

    radialProfile = ffn.functions.Graph(
        name="radialProfile",
        start=ffn.Vector(fuel_ri, 0.0, fuel_length / 2),
        end=ffn.Vector(clad_ro, 0.0, fuel_length / 2),
        fields=["D", "Bu", "T"],
        nPoints=100,
        writeControl="timeStep",
        interpolationScheme="cellPointFace"
    )

    model.add_function_object([fuelCenterline, radialProfile])
    
    return model, rod_mesh


def run_case(
    lhgr: float = DEFAULT_LHGR,
    h_gap: float = DEFAULT_HGAP,
    case_name: str | None = None,
):
    """Build model with given (lhgr, h_gap, case_name), export & run it."""
    model, rod_mesh = build_model(lhgr=lhgr, h_gap=h_gap, case_name=case_name)

    print(f"Running case: P={lhgr/1e3:.0f} kW/m, hGap={h_gap:.2e}")
    ffn.allclean(model=model)
    model.export_to_openfoam()
    ffn.run_preprocessing(model=model)
    ffn.run(model=model)

    return model, rod_mesh


if __name__ == "__main__":
    # baseline single case
    run_case()