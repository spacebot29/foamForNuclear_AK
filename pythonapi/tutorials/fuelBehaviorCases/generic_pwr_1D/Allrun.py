#!/bin/python3
#==============================================================================*
# Imports

import foamForNuclear as ffn
import foamForNuclear.mesh as mesh
import foamForNuclear.boundaryConditions as bc
import foamForNuclear.thermomechanicalMaterial as mat
from foamForNuclear.solvers.offbeat import *
import foamForNuclear.offbeat_lib.materials as materials
import foamForNuclear.offbeat_lib.materials.properties as properties
import foamlib
from foamForNuclear.common import *

import matplotlib.pyplot as plt

from attrs import asdict

#==============================================================================*
# Geometry

scale = 0.001; wedge_angle = 0.25

fuel_length = 3000; plenum_length = 100
fuel_ri = 0.0; fuel_ro = 4.5
clad_ri = 4.565; clad_ro = 5.315

fuel_nr = 30; clad_nr = 10
slices = 10

fuelMesh = mesh.rod_1d(
    scale = scale,
    wedge_angle = wedge_angle,
    fuel_length = fuel_length,
    fuel_ri = fuel_ri,
    fuel_ro = fuel_ro,
    clad_ri = clad_ri,
    clad_ro = clad_ro,
    plenum_length = plenum_length,
    fuel_nr=fuel_nr,
    clad_nr=clad_nr,
    slices=slices,
)

#==============================================================================*
# Fields and fields

timeFolder0 = ffn.TimeFolder(0)

T = ffn.fields.Temperature()
T = ffn.Field("T", dimensions=ffn.Dimension(default='T'), internalField=300)
T.prepare_boundary_field(fuelMesh)
T.set_boundary_condition("fuelOuter", bc.FuelRodGap(value=T.internalField, roughness=2.2e-6))
T.set_boundary_condition("cladInner", bc.FuelRodGap(value=T.internalField, roughness=0.5e-6))
T.set_boundary_condition("cladOuter", bc.FixedValue(value=600))

D = ffn.fields.()
D = ffn.Field("D", dimensions=ffn.Dimension(default='D'), internalField=ffn.Vector(0,0,0))
D.prepare_boundary_field(fuelMesh)
D.set_boundary_condition("fuelOuter", bc.GapContact(value=D.internalField, penaltyFactor=0.1, relaxInterfacePressure=0.1))
D.set_boundary_condition("cladInner", bc.GapContact(value=D.internalField, penaltyFactor=0.1, relaxInterfacePressure=0.1))

coolantPressureList = ffn.Table([
    (0, 1e5),
    (3600, 1e7),
    (1.26e8, 1e7),
], "")
D.set_boundary_condition("cladOuter", bc.CoolantPressure(value=D.internalField, coolantPressureList=coolantPressureList))

neutronFlux0 = ffn.Field("neutronFlux0", dimensions=ffn.Dimension(default='flux'), internalField = 0)
neutronFlux0.prepare_boundary_field(fuelMesh)
neutronFlux0.set_boundary_condition("cladInner", bc.FixedValue(0))
neutronFlux0.set_boundary_condition("cladOuter", bc.FixedValue(0))
neutronFlux0.set_boundary_condition("fuelOuter", bc.FixedValue(1))

gapGas = ffn.GapGas(gasPressure=2.25e6)

timeFolder0.append([T, D, neutronFlux0, gapGas])


# #==============================================================================*
# # Solver

offbeatSolver = ffn.OffbeatSolver(
    solver='offbeat',
    mesh=fuelMesh,
    thermalSolver=ffn.SolidConductionThermalSolver(),
    mechanicsSolver=ffn.SmallStrainMechanicsSolver(cylindricalStress=True),
    neutronicsSolver=ffn.DiffusionNeutronicsSolver(),
    elementTransportSolver=ffn.ElementTransportSolver(),
    materialProperties="byZone",
    burnup=ffn.LassmannBurnup(),
    fissionGasRelease=ffn.SciantixFissionGasRelease(nFrequency=1, relax=1),
    gapGasModel=ffn.FrapconGapGasModel()
)

offbeatSolver.rheology.modifiedPlaneStrain = True
offbeatSolver.rheology.springModulus = 3500
offbeatSolver.rheology.coolantPressureList = coolantPressureList

offbeatSolver.gapGasModel.gapPatches=["fuelOuter", "cladInner"]
offbeatSolver.gapGasModel.topFuelPatches=["fuelTop"]
offbeatSolver.gapGasModel.bottomFuelPatches=["fuelBottom"]

offbeatSolver.heatSource = ffn.TimeDependentLhgrHeatSource(
    timePoints=[0, 3600, 1.26E+08],
    lhgr=[0, 200e2, 100e2],
    materials= ["fuel",],
    axialProfile=ffn.TimeDependentTabulatedAxialProfileOffbeat(
        timePoints=[
            0.00E+00, 1.58E+07, 3.15E+07, 3.16E+07, 4.73E+07, 6.31E+07, 6.32E+07,
            7.88E+07, 9.46E+07, 9.47E+07, 1.10E+08, 1.26E+08
        ],
        axialLocations=[
            0, 0.090909090909091, 0.181818181818182, 0.272727272727273,
            0.363636363636364, 0.454545454545455, 0.545454545454546,
            0.636363636363636, 0.727272727272727, 0.818181818181818,
            0.909090909090909, 1
        ],
        data=Table([
            ( 0.469787352107652, 0.913850849204304, 1.19921124080937, 1.32281654412493, 1.3457064151093, 1.29840068174161, 1.21141917200103, 1.08628787728651, 0.942844685784499, 0.767355674904378, 0.541508947858657, 0.271408470243168 ),
            ( 0.625964954658454, 1.03050615457391, 1.13900379439798, 1.13280392926518, 1.10335456988436, 1.08630494076915, 1.07235524422034, 1.06305544652113, 1.04135591855632, 0.977807300945077, 0.811960908642572, 0.457018629789547 ),
            ( 0.807036867064403, 1.11329355973688, 1.10701137116924, 1.05518331548621, 1.01749018408036, 1.00178471266126, 0.997073071235531, 1.00335525980317, 1.02063127836418, 1.023772372648, 0.942103921268676, 0.629565040028555 ),
            ( 0.469787352107652, 0.913850849204304, 1.19921124080937, 1.32281654412493, 1.3457064151093, 1.29840068174161, 1.21141917200103, 1.08628787728651, 0.942844685784499, 0.767355674904378, 0.541508947858657, 0.271408470243168 ),
            ( 0.625964954658454, 1.03050615457391, 1.13900379439798, 1.13280392926518, 1.10335456988436, 1.08630494076915, 1.07235524422034, 1.06305544652113, 1.04135591855632, 0.977807300945077, 0.811960908642572, 0.457018629789547 ),
            ( 0.807036867064403, 1.11329355973688, 1.10701137116924, 1.05518331548621, 1.01749018408036, 1.00178471266126, 0.997073071235531, 1.00335525980317, 1.02063127836418, 1.023772372648, 0.942103921268676, 0.629565040028555 ),
            ( 0.469787352107652, 0.913850849204304, 1.19921124080937, 1.32281654412493, 1.3457064151093, 1.29840068174161, 1.21141917200103, 1.08628787728651, 0.942844685784499, 0.767355674904378, 0.541508947858657, 0.271408470243168 ),
            ( 0.625964954658454, 1.03050615457391, 1.13900379439798, 1.13280392926518, 1.10335456988436, 1.08630494076915, 1.07235524422034, 1.06305544652113, 1.04135591855632, 0.977807300945077, 0.811960908642572, 0.457018629789547 ),
            ( 0.807036867064403, 1.11329355973688, 1.10701137116924, 1.05518331548621, 1.01749018408036, 1.00178471266126, 0.997073071235531, 1.00335525980317, 1.02063127836418, 1.023772372648, 0.942103921268676, 0.629565040028555 ),
            ( 0.469787352107652, 0.913850849204304, 1.19921124080937, 1.32281654412493, 1.3457064151093, 1.29840068174161, 1.21141917200103, 1.08628787728651, 0.942844685784499, 0.767355674904378, 0.541508947858657, 0.271408470243168 ),
            ( 0.625964954658454, 1.03050615457391, 1.13900379439798, 1.13280392926518, 1.10335456988436, 1.08630494076915, 1.07235524422034, 1.06305544652113, 1.04135591855632, 0.977807300945077, 0.811960908642572, 0.457018629789547 ),
            ( 0.807036867064403, 1.11329355973688, 1.10701137116924, 1.05518331548621, 1.01749018408036, 1.00178471266126, 0.997073071235531, 1.00335525980317, 1.02063127836418, 1.023772372648, 0.942103921268676, 0.629565040028555 ),
        ], ""),
        axialInterpolationMethod="linear",
        burnupInterpolationMethod="linear",
    ),
    radialProfile=ffn.FromBurnupRadialProfileOffbeat()
)

offbeatSolver.fastFlux = ffn.TimeDependentFastFlux(
    timePoints=[0, 3600, 1.26e8],
    fastFlux=[0, 2e13, 1e13],
    timeInterpolationMethod="linear",
    materials=["fuel", "cladding"],
    axialProfile=ffn.FlatAxialProfileOffbeat()
)


# #==============================================================================*
# # Materials
enrichment = 0.045
UDict = ffn.offbeat_lib.materials.IsotopesDict(
    name="U", 
    ratioOverMetal=1.0, 
    weightFractions=Table((
        (235, enrichment),
        (238, 1-enrichment)), type=''))

uo2 = materials.UO2(
    name = 'fuel',
    rGrain = 2.8e-5,
    oxygenMetalRatio = 2.0,
    density = properties.density.UO2Constant(densityFraction=0.95, theoreticalDensity=10960),
    conductivity = properties.conductivity.UO2MATPRO(densityFraction=0.95),
    heatCapacity = properties.heat_capacity.UO2MATPRO(),
    emissivity = properties.emissivity.UO2RELAP(),
    YoungModulus = properties.young_modulus.UO2MATPRO(),
    PoissonRatio = properties.poisson_ratio.UO2Constant(),
    thermalExpansion = properties.thermal_expansion.UO2RELAP(),
    densification = behaviour._densification.UO2FRAPCON(densityFraction=0.95, resinteringDensityChange=0.3),
    swelling = behaviour.swelling.UO2FRAPCON(),
    relocation = behaviour.relocation.UO2FRAPCON(GapCold=(2*(clad_ri-fuel_ro)*scale), DiamCold=(2*fuel_ro*scale), outerPatch="fuelOuter"),
    isotopes = OpenFOAMListDict(ffn.offbeat_lib.materials.IsotopesDict, "isotopes",(UDict,)),
)


# zircaloy = ffn.offbeat_lib.materials.Zircaloy()
offbeatSolver.add_material(uo2)
# offbeatSolver.add_material(mat.UO2(
#     name=fuelBlock.name,
#     Tref=293,
#     enrichment=0.045,
#     rGrain=2.8e-5,
#     GdContent=0,
#     theoreticalDensity=10960,
#     densityFraction=0.95,
#     dishFraction=0,
#     resinteringDensityChange=0.3,
#     GapCold=0.13e-3,
#     DiamCold=fuelRadius * fuelMesh.scale,
#     recoveryFraction=0.5,
#     outerPatch="fuelOuter",
#     isotropicCracking=True,
#     nCracksMax=12,
#     rheologyModel=mat.ElasticityRheologyModel()
# ))

# offbeatSolver.add_material(mat.Zircalloy(
#     name=cladBlock.name,
#     Tref=293,
#     rheologyModel=mat.MisesPlasticCreepRheologyModel(
#         yieldStressModel=mat.HardningYieldStressModel(ffn.Table([
#             (0, 250e6)
#         ])),
#         creepModel=mat.LimbackCreepModel()
#     )
# ))

# offbeatSolver.fvSchemes.d2dt2Schemes['default'] = 'steadyState'

# offbeatSolver.stressAnalysis.nCorrectors = 3
# offbeatSolver.stressAnalysis.maxOuterIter = 1000
# offbeatSolver.stressAnalysis.D = ffn.Vector(1e-5, 1, 1e-5)
# offbeatSolver.stressAnalysis.T = 1e-5
# offbeatSolver.stressAnalysis.neutronFlux = 1e-5
# offbeatSolver.stressAnalysis.relD = 1e-6
# offbeatSolver.stressAnalysis.relT = 1e-6
# offbeatSolver.stressAnalysis.relneutronFlux0 = 1e-6

# offbeatSolver.fvSolution.relaxationFactors['fields']['D'] = 0.8


# #==============================================================================*
# # Settings

model = ffn.Model()
model.add_solver(offbeatSolver)
model.add_time_folder(timeFolder0)

settings: ffn.ControlDict = model.settings

settings.application = 'offbeat'
# settings.endTime = 3.15E+07
# settings.deltaT = 1
# settings.writeControl = 'timeStep'
# settings.writeInterval = 100
# settings.writePrecision = 6
# settings.timePrecision = 20
# settings.runTimeModifiable = True
# settings.adjustTimeStep = True
# settings.maxDeltaT = 6.048e5
# settings.minDeltaT = 0.001
# settings.maxRelativeDeltaTIncrease = 1e9
# settings.minRelativeDeltaTDecrease = 1e9
# settings.maxRelativePowerIncrease = 1e9
# settings.maxRelativePowerDecrease = 1e9
# settings.maxBurnupIncrease = 0.1
# settings.maxAverageCreep = 1e-4
# settings.maxMaximumCreep = 1e-4
# settings.maxFGR = 1e-8

# probes = ffn.Probes(
#     name="probes",
#     fields=['T', 'Bu'],
#     probeLocations=[ffn.Vector(0, 0, 1.5)],
#     enabled=True
# )

# settings.add_function_object(probes)


# print(model)

# #==============================================================================*
# # Export to OpenFOAM

ffn.allclean()
model.export_to_openfoam()


# # #==============================================================================*
# # # Pre-processing

# # scalingVector = [100, 1, 1]

# # ffn.run_preprocessing(model=model)
# # model.plot_mesh(region=fuelMesh, scalingVector=scalingVector, show_edges=True)
# # model.plot_mesh(region=fuelMesh, scalingVector=scalingVector, show_edges=True, normal='y')
# # print(asdict(offbeatSolver.heatSource))
# # print(asdict(offbeatSolver.gapGasModel))


# # solverDict["thermalSolverOptions"] = asdict(offbeatSolver.thermalSolver)

# # print(data)

# # patch = {
# #     ("thermal",): {"type": "steady", "Q": 1.3e6},
# #     ("gap",):     {"patches": ["gap1", "gap2"]},
# # }
# # with solverDict as f:
# #     f.update(patch)  


# solverDict = FoamFile("constant/solverDict")

# # mechanicsSolverOptions = solverDict["mechanicsSolverOptions"]
# # heatSourceOptions = solverDict["heatSourceOptions"]

# # multiMaterialCorrection = OpenFOAMDict(mechanicsSolverOptions["multiMaterialCorrection"])
# # print(multiMaterialCorrection)


# # data = Table(heatSourceOptions["axialProfile"]["data"])
# # print(data)
# # 
# # solverDict["heatSourceOptions"]["type"] = "timeDependentLhgr"
# # solverDict["heatSourceOptions"]["axialProfile"]["type"] = "timeDependentTabulated"
# # print(solverDict["heatSourceOptions"]["axialProfile"]["timePoints"])

# ## Testing reading capabilities
# # solver = HeatSource.import_from_openfoam("constant/solverDict", "heatSourceOptions")
# # print(f"{solver!r}")

# # solver = MechanicsSolver.import_from_openfoam("constant/solverDict", "mechanicsSolverOptions")
# # print(solver) 

# # solver = GapGasModel.import_from_openfoam("constant/solverDict", "gapGasOptions")
# # print(solver)  

# # solver = ThermalSolver.import_from_openfoam("constant/solverDict", "thermalSolverOptions")
# # print(solver) 

# # solver = Corrosion.import_from_openfoam("constant/solverDict", "corrosionOptions")
# # print(solver)   

# # solver = FissionGasRelease.import_from_openfoam("constant/solverDict", "fgrOptions")
# # print(solver) 

# # solver = Burnup.import_from_openfoam("constant/solverDict", "burnupOptions")
# # print(solver) 

# # solver = SliceMapper.import_from_openfoam("constant/solverDict", "mapperOptions")
# # print(solver) 

# # solver = NeutronicsSolver.import_from_openfoam("constant/solverDict", "neutronicsSolverOption")
# # print(solver) 

# # solver = ElementTransportSolver.import_from_openfoam("constant/solverDict", "elementTransportOptions")
# # print(solver) 

# # solver = FastFlux.import_from_openfoam("constant/solverDict", "fastFluxOptions")
# # print(solver) 

# # solver = Rheology.import_from_openfoam("constant/solverDict", "rheologyOptions")
# # print(solver) 

# # ### Testing thermo mechanical properties & behavioral models
# # conductivity = ffn.offbeat_lib.properties.conductivity.Constant(k=2)
# # print(conductivity)

# # failure = ffn.offbeat_lib.behaviour.failure.ZyRIAJernkvistModified(
# #     phi=1, meanHydrogenConcentration=1.0, rimThickness="a", cladOuterRadius=1.0, rimHydrogenConcentration=1.0)
# # print(failure)

# # law = ffn.offbeat_lib.laws.misesPlasticity()
# # print(law)

# # uo2 = ffn.offbeat_lib.materials.FuelMaterial()
# # print(uo2)
# # uo2 = ffn.offbeat_lib.materials.UO2()
# # print(uo2)
# # #==============================================================================*
# # # Simulation

# # ffn.run(model=model)


# # #==============================================================================*
# # # Post-processing

# # lastTime = model.get_time_steps()[-1]

# # for fieldName in ['T', 'Bu']:
# #     model.plot_mesh(
# #         region=fuelMesh,
# #         time=lastTime,
# #         fieldName=fieldName,
# #         cmap="RdBu_r",
# #         normal='y',
# #         scalingVector=scalingVector
# #     )


# # # Extract data from probe

# # T, points = probes.read_from_case(
# #     startTime=0,
# #     fieldName='T'
# # )
# # Bu, points = probes.read_from_case(
# #     startTime=0,
# #     fieldName='Bu'
# # )

# # time = [t/24/3600 for t in list(T.keys())]
# # Tlist = [val[0] for val in T.values()]
# # Bulist = [val[0]/1000 for val in Bu.values()]


# # fig, axT = plt.subplots(figsize=(5, 4), dpi=200)
# # axBu = axT.twinx()

# # color = 'tab:red'
# # axT.plot(time, Tlist, label= "Temperature", color=color)
# # axT.tick_params(axis='y', labelcolor=color)
# # axT.set_xlabel('Time, days')
# # axT.set_ylabel('Temperature, K', color=color)

# # color = 'tab:blue'
# # axBu.plot(time, Bulist, '-.', label= "Burnup", color=color)
# # axBu.tick_params(axis='y', labelcolor=color)
# # axBu.set_ylabel('Burnup, MWd/kg', color=color)

# # fig.legend()

# # fig.tight_layout()
# # fig.savefig("fig_results_T_Bu.png")


# # #==============================================================================*

from foamForNuclear import fields

from foamForNuclear import offbeat_lib

from foamForNuclear.offbeat_lib.materials import behaviour




behaviour.densification