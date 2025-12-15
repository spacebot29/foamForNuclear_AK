# case.py
import foamForNuclear as ffn

mm = 1e-3
fuel_length = 1.0 * mm
fuel_ri     = 0.0 * mm
fuel_ro     = 4.65 * mm

fuel_nr = 1000
slices  = 1

time_pts_days = [0, 1096]
lhgr_W_per_m  = [60e3, 60e3]


def build_model():
    # 1) Mesh
    rod_mesh = ffn.mesh.rod_1d(
        fuel_length=fuel_length,
        fuel_ri=fuel_ri,
        fuel_ro=fuel_ro,
        fuel_nr=fuel_nr,
        fuel_grading_nr=0.1,
        slices=slices,
        layout="fuel_only",
    )

    # 2) Fields
    neutronFlux = ffn.fields.NeutronFlux0(internalField=0.0)
    neutronFlux.set_boundary_condition(
        "fuelOuter",
        ffn.boundaryConditions.FixedValue(value=1),
    )

    # 3) Materials
    uo2 = ffn.offbeat_lib.materials.UO2.preset_lwr(
        name="fuel",
        enrichment=0.046,
    )

    # 4) Solver
    solver = ffn.solvers.offbeat.OffbeatSolver(mesh=rod_mesh)
    solver.neutronicsSolver = ffn.offbeat_lib.offbeat_models.DiffusionNeutronicsSolver()
    solver.burnup           = ffn.offbeat_lib.offbeat_models.LassmannBurnup(convergencePrecision=1e-6)
    solver.sliceMapper      = ffn.offbeat_lib.offbeat_models.AutoAxialSliceMapper()

    solver.heatSource = ffn.offbeat_lib.offbeat_models.TimeDependentLhgrHeatSource(
        timePoints=time_pts_days,
        lhgr=lhgr_W_per_m,
        axialProfile=ffn.offbeat_lib.offbeat_models.FlatAxialProfileOffbeat(),
        radialProfile=ffn.offbeat_lib.offbeat_models.FlatRadialProfileOffbeat(),
        materials=("fuel",),
    )

    solver.add_material([uo2])
    solver.stressAnalysis.maxOuterIter = 1

    # 5) Settings + functions
    model = ffn.Model(settings=ffn.control.ControlDictOffbeat())
    model.add_solver(solver)
    model.add_field(neutronFlux)

    settings = model.settings
    settings.application   = "offbeat"
    settings.endTime       = 600
    settings.deltaT        = 1
    settings.writeControl  = "timeStep"
    settings.writeInterval = 100
    settings.userTime      = "days"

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
        end=ffn.Vector(fuel_ro, 0.0, fuel_length / 2),
        fields=["D", "Bu", "T", "N_U", "N_U235", "N_U238",
                "N_Pu238", "N_Pu239", "N_Pu240", "N_Pu241", "N_Pu242"],
        nPoints=fuel_nr,
        writeControl="timeStep",
    )

    volAverage = ffn.functions.VolFieldValue(
        name="volAverage",
        fields=["D", "Bu", "T", "N_U", "N_U235", "N_U238",
                "N_Pu238", "N_Pu239", "N_Pu240", "N_Pu241", "N_Pu242"],
        operation="volAverage",
        regionName="fuel",
    )

    sumFields = ffn.functions.VolFieldValue(
        name="sum",
        fields=["N_U", "N_U235", "N_U238",
                "N_Pu238", "N_Pu239", "N_Pu240", "N_Pu241", "N_Pu242"],
        operation="volIntegrate",
        regionName="fuel",
    )

    model.add_function_object([fuelCenterline, radialProfile, volAverage, sumFields])
    
    return model, rod_mesh


if __name__ == "__main__":
    model, rod_mesh = build_model()

    print(model)
    ffn.allclean()
    model.export_to_openfoam()
    ffn.run_preprocessing(model=model)
    ffn.run(model=model)