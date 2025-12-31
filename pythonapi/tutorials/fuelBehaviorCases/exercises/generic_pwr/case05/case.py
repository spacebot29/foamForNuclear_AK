# %% Imports

from foamForNuclear import (
    mesh, functions, fields, boundaryConditions as bc, offbeat_lib as offbeat)
from foamForNuclear.common import Table
from foamForNuclear.model import OffbeatCase
from foamForNuclear.offbeat_lib import materials, behaviour


# %% Parameters (edit here)
mm = 1e-3

fuel_length      = 110.0 * mm
plenum_length    = 10.0  * mm

fuel_ri          = 0.0   * mm
fuel_ro          = 4.5   * mm

gap              = 0.06  * mm
clad_thickness   = 0.7   * mm

clad_ri          = fuel_ro + gap
clad_ro          = clad_ri + clad_thickness

fuel_nr = 30
clad_nr = 10
slices  = 1

T0    = 293.0     # K
Tcold = 573.0     # K
h_gap = 5000.0    # W/(m^2 K)

# Power profile (days, W/m)
time_pts_days = [0, 0.04, 364, 364.04, 365]
lhgr_W_per_m  = [0, 40000, 40000, 0, 0]
# Fast flux (n/cm2/s)
phi  = [0, 1e14, 1e14, 0, 0]

def build_case():
    # %% 1) Geometry and mesh
    rod_mesh = mesh.rod_1d(
        fuel_length=fuel_length,
        plenum_length=plenum_length,
        fuel_ri=fuel_ri,
        fuel_ro=fuel_ro,
        clad_ri=clad_ri,
        clad_ro=clad_ro,
        fuel_nr=fuel_nr,
        clad_nr=clad_nr,
        slices=slices,
    )

    # %% 2) Field & BCs
    T = fields.Temperature(
        internalField=T0,
        boundaryField={
            "fuelOuter": bc.FuelRodGap(value=T0, roughness=2e-6),
            "cladInner": bc.FuelRodGap(value=T0, roughness=0.5e-6),
            "cladOuter": bc.FixedValue(value=Tcold),
            }
        )
    
    coolantPressureList = Table([
        (0, 1e7),
        (365, 1e7),
    ], "")

    D = fields.Displacement(
        internalField=[0, 0, 0],
        boundaryField={
            "fuelOuter": bc.GapContact(value=[0, 0, 0], penaltyFactor=0.1, relaxInterfacePressure=0.1),
            "cladInner": bc.GapContact(value=[0, 0, 0], penaltyFactor=0.1, relaxInterfacePressure=0.1),
            "cladOuter": bc.CoolantPressure(value=[0, 0, 0], coolantPressureList=coolantPressureList),
            }
        )
    
    gapGas = fields.GapGas(gasPressure=2.0e6)

    # %% 3) Materials
    uo2 = materials.UO2.preset_lwr(
        name="fuel", 
        densityFraction=0.95, 
        theoreticalDensity=10960,
    )
    
    uo2.densification = behaviour.densification.Empirical(
        densificationDensityChange=0.01,
        densificationTimeConstant=1000
    )    
    uo2.relocation = behaviour.relocation.UO2Frapcon(
        GapCold=(clad_ri-fuel_ro)*2,
        DiamCold=fuel_ro*2,
        outerPatch="fuelOuter"
    )
    
    zircaloy = materials.Constant.preset(name="cladding", k=21)

    # %% 4) OffbeatCase and physics setup
    case = OffbeatCase(mesh=rod_mesh, caseFolder="case")

    case.burnup = offbeat.burnup.FromPower()

    case.thermalSolver = offbeat.thermal_solver.SolidConduction()
    
    case.heatSource = offbeat.heat_source.TimeDependentLhgr(
        timePoints=time_pts_days,
        lhgr=lhgr_W_per_m,
        materials=("fuel",)
    )
    
    case.fastFlux = offbeat.fast_flux.TimeDependent(
        timePoints=time_pts_days,
        fastFlux=phi,
        materials=("fuel", "zircaloy",)
    )

    case.mechanicsSolver = offbeat.mechanics_solver.SmallStrain()

    case.gapGasModel = offbeat.gap_gas.Frapcon(
        gapPatches=["fuelOuter", "cladInner"],
        topFuelPatches=["fuelTop"],
        bottomFuelPatches=["fuelBottom"],
    )

    case.materials = [uo2, zircaloy]

    case.fields = [T, D, gapGas]

    # %%  5) Settings + functions
    case.stressAnalysis.maxOuterIter = 100

    case.settings.endTime       = 365
    case.settings.deltaT        = 0.01
    case.settings.writeControl  = "timeStep"
    case.settings.writeInterval = 1
    case.settings.userTime      = "days"

    case.settings.adjustableTimeStep         = True
    case.settings.maxDeltaT                  = 7
    case.settings.minDeltaT                  = 0.01
    case.settings.maxRelativeDeltaTIncrease  = 1e9
    case.settings.minRelativeDeltaTDecrease  = 1e9
    case.settings.maxRelativePowerIncrease   = 1e9
    case.settings.maxRelativePowerDecrease   = 1e9

    # %% 6) FunctionObjects
    fuelCenterline = functions.Probes(
        name="fuelCenterline",
        fields=['T', 'Bu'],
        probeLocations=[[0.0, 0.0, fuel_length/2]],  # NOTE: in meters;
        enabled=True
    )

    radialProfile = functions.Graph(
        name="radialProfile",
        start=[fuel_ri, 0.0, fuel_length/2],
        end=[fuel_ro, 0.0,  fuel_length/2],
        fields=['T']
    )

    case.functions = [fuelCenterline, radialProfile]

    return case, rod_mesh

if __name__ == "__main__":
    case, rod_mesh = build_case()