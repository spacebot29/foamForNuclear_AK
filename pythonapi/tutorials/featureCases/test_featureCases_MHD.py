"""
Tests of the MHD feature-case tutorials of the Python API, 2D_HuntFlow, 2D_HuntFlowExplicitWalls and
2D_HuntFlowHeatedWalls, and of the MHD objects of the API.

- test_dictionaries: the case each Python tutorial writes, once meshed, has the same meshes (byte for
  byte) and the same dictionaries as the committed tutorial (tutorials/featureCases/<name>), apart from
  the differences listed in EXPECTED_DIFFERENCES and in the READMEs: entries that the API writes for
  every GeN-Foam case and that these cases do not read, the tutorial's obsolete `nMoles`, its
  decomposeParDict files (parallel runs only) and the group names of regionProperties. About 10 s each.
- test_pressure_drop (slow): the Python tutorial runs, and its pressure-drop coefficient K is within
  1.5 % of the reference value K_ref, and within 0.1 % of the result of the committed tutorial (its
  README): the inputs are the same. About 2-4 min each. The 1.5 % is the K tolerance of the Alltest of
  2D_HuntFlow and 2D_HuntFlowExplicitWalls; the Alltest of 2D_HuntFlowHeatedWalls checks K otherwise
  (see CASES), and its checks are run too (post.checks: wall temperatures, heat flux, energy balance,
  K against the frozen-conductivity reference, K relative to the uniform wall).
- test_mhd_*: the checks of the MHD classes of the API; the files they write are read back with foamlib.
- test_temperature_coupled_baffle_mixed, test_vol_field_value_whole_mesh, test_offbeat_polynomial_coeffs:
  the conjugate-heat-transfer condition (compressible::turbulentTemperatureCoupledBaffleMixed), a
  volFieldValue over the whole mesh (regionType all) and the OFFBEAT polynomial properties, which
  2D_HuntFlowHeatedWalls uses.

Run from this folder, e.g. `pytest -m "not slow"` or `pytest -m slow`.
"""
import os

import pytest

from conftest import (
    compare_cases, copy_tutorial, last_pressure_gradient, reference_case, run_python
)

A, MU, U0 = 0.0125, 1.8e-3, 0.01    # half-width [m], viscosity [Pa s], mean velocity [m/s]
TOLERANCE = 0.015                   # K/K_ref: as the Alltests of 2D_HuntFlow, 2D_HuntFlowExplicitWalls

# K_ref: reference value. 2D_HuntFlow: Hunt's flow, Ha = 1000 (Morozov 2026, Table 4.1).
# 2D_HuntFlowExplicitWalls: c = 1e-3, Ha = 1000 (Morozov 2026, Table 4.2).
# 2D_HuntFlowHeatedWalls: the thin-wall series solution at Ha = 999.7, with the conductance ratios of the
# heated and the cooled wall, c = 0.783e-3 and 0.999e-3. From the READMEs: the series gives 2020.4 for
# both walls at c = 1e-3 (README of 2D_HuntFlowExplicitWalls) and -5.293 % for the heated case (README of
# the tutorial), so 2020.4 x (1 - 5.293 %) = 1913.46, 1.6e-5 above 1913.43 by rounding. The tutorial's
# Alltest does not compare K with it: it checks K against a frozen-conductivity reference (2e-4) and K
# relative to the uniform wall against -5.293 % (0.1 %), which post.checks repeats here.
# K_tutorial: the result of the committed tutorial (its README.md).
CASES = {
    "2D_HuntFlow": {"K_ref": 95860, "K_tutorial": 96780},
    "2D_HuntFlowExplicitWalls": {"K_ref": 2021, "K_tutorial": 2010.8},
    "2D_HuntFlowHeatedWalls": {"K_ref": 1913.43, "K_tutorial": 1904.50},
}
TOLERANCE_TUTORIAL = 0.001

# Differences between the case written by the API and the committed tutorial (see the READMEs)
_API_DEFAULTS = {
    ("only in API", "system/controlDict", "/maxCo"),
    ("only in API", "system/controlDict", "/maxDeltaT"),
    ("only in API", "system/controlDict", "/maxPowerVariation"),
    ("only in API", "system/controlDict", "/removeBaffles"),
    ("only in API", "system/fluidRegion/fvSchemes", "/d2dt2Schemes"),
    ("only in API", "system/fluidRegion/fvSchemes", "/fluxRequired"),
    ("only in API", "system/regionsDict", "/meshDeformation"),
    ("only in tutorial", "constant/fluidRegion/thermophysicalProperties", "/mixture/specie/nMoles"),
}
EXPECTED_DIFFERENCES = {
    "2D_HuntFlow": _API_DEFAULTS | {
        ("file only in API", "constant/regionProperties", ""),
        ("file only in tutorial", "system/fluidRegion/decomposeParDict", ""),
    },
    "2D_HuntFlowExplicitWalls": _API_DEFAULTS | {
        ("only in API", "system/wallRegion/fvSchemes", "/d2dt2Schemes"),
        ("only in API", "system/wallRegion/fvSchemes", "/fluxRequired"),
        ("only in API", "system/wallRegion/fvSolution", "/relaxationFactors"),
        ("differs", "constant/regionProperties", "/regions"),
        ("file only in tutorial", "system/decomposeParDict", ""),
        ("file only in tutorial", "system/fluidRegion/decomposeParDict", ""),
        ("file only in tutorial", "system/wallRegion/decomposeParDict", ""),
    },
    "2D_HuntFlowHeatedWalls": _API_DEFAULTS | {
        ("only in API", "system/wallE/fvSchemes", "/d2dt2Schemes"),
        ("only in API", "system/wallE/fvSchemes", "/fluxRequired"),
        ("only in API", "system/wallE/fvSolution", "/relaxationFactors"),
        # OFFBEAT region: options written with the values that OFFBEAT uses, or that this case
        # does not use (README of the Python tutorial)
        ("only in API", "constant/wallTM/thermoMechanicalProperties", "/thermalSolver/calculateEnthalpy"),
        *{("only in API", "constant/wallTM/thermoMechanicalProperties", f"/mechanicsSolver/{key}")
          for key in ("forceSummary", "cylindricalStress", "sphericalStress", "RhieChowCorrection",
                      "RhieChowScaleFactor", "multiMaterialCorrection")},
        *{("only in API", "constant/wallTM/thermoMechanicalProperties", f"/materials/{zone}/conductivity/T0")
          for zone in ("heatedWall", "cooledWall")},
        *{("only in API", "system/wallTM/fvSolution", f"/stressAnalysis/{key}")
          for key in ("D", "T", "neutronFlux0", "referencePairs", "useRelResD", "useRelResT",
                      "useRelResNeutronFlux0")},
        ("only in API", "system/wallTM/fvSolution", "/relaxationFactors/equations"),
        ("only in API", "system/wallTM/fvSolution", "/relaxationFactors/fields"),
        # The library of the function objects, written quoted by the API
        *{("differs", "system/controlDict", f"/functions/{fo}/libs")
          for fo in ("TheatedOuter", "TheatedInterface", "TcooledInterface", "qCooledOuter",
                     "powerHeatSource")},
        ("differs", "constant/regionProperties", "/regions"),
        # The tutorial meshes wallE with the blockMeshDict of wallTM (same mesh)
        ("file only in API", "system/wallE/blockMeshDict", ""),
        ("file only in tutorial", "system/decomposeParDict", ""),
        ("file only in tutorial", "system/fluidRegion/decomposeParDict", ""),
        ("file only in tutorial", "system/wallTM/decomposeParDict", ""),
        ("file only in tutorial", "system/wallE/decomposeParDict", ""),
    },
}

# Regions that the tutorial's Allrun meshes from another region's blockMeshDict
MESH_DICTS = {
    "2D_HuntFlowHeatedWalls": {"wallE": "system/wallTM/blockMeshDict"},
}

_WRITE_AND_MESH = (
    "import foamForNuclear as ffn\n"
    "from case import build_case\n"
    "case = build_case()[0]\n"
    "case.clean()\n"
    "case.export_to_openfoam()\n"
    "ffn.run_preprocessing(case)\n"
)


@pytest.mark.parametrize("name", list(CASES))
def test_dictionaries(name, tmp_path):
    tutorial = copy_tutorial(name, tmp_path)
    run_python(tutorial, _WRITE_AND_MESH)
    reference = reference_case(name, tmp_path, MESH_DICTS.get(name))

    differences = compare_cases(os.path.join(tutorial, "case"), reference)

    unexpected = differences - EXPECTED_DIFFERENCES[name]
    assert not unexpected, "unexpected differences:\n" + "\n".join(map(str, sorted(unexpected)))


@pytest.mark.slow
@pytest.mark.parametrize("name", list(CASES))
def test_pressure_drop(name, tmp_path):
    tutorial = copy_tutorial(name, tmp_path)
    run_python(tutorial, "import runpy; runpy.run_path('run.py', run_name='__main__')")

    G = last_pressure_gradient(os.path.join(tutorial, "case"))
    K = G * A**2 / (MU * U0)
    K_ref, K_tutorial = CASES[name]["K_ref"], CASES[name]["K_tutorial"]
    assert abs(K / K_ref - 1) <= TOLERANCE, f"K = {K:.1f}, reference {K_ref}"
    assert abs(K / K_tutorial - 1) <= TOLERANCE_TUTORIAL, f"K = {K:.1f}, committed tutorial {K_tutorial}"
    if name == "2D_HuntFlowHeatedWalls":
        # The checks of the tutorial's Alltest (post.checks): exit status 1 if one fails
        run_python(tutorial, "import sys\nfrom case import build_case\nfrom post import checks\n"
                             "sys.exit(0 if checks(build_case()[0]) else 1)")


# ---------------------------------------------------------------------------
# MHD objects of the API (no OpenFOAM needed)

def test_mhd_sigma_model(tmp_path, monkeypatch):
    import foamForNuclear as ffn

    monkeypatch.chdir(tmp_path)
    sigma = ffn.solvers.mhd.SigmaModel(sigmaCoeffs=[749550, -591.75])
    assert sigma.is_temperature_dependent
    assert sigma.coefficients() == [749550, -591.75, 0, 0, 0, 0, 0, 0]
    assert sigma.value(600) == pytest.approx(394500)
    sigma.region = "wall"
    os.makedirs("constant/wall")
    sigma.export_to_openfoam(extraEntries={"uniformT": 600, "jouleHeating": True})
    text = open("constant/wall/sigmaProperties").read()
    assert "sigmaCoeffs     (749550 -591.75 0 0 0 0 0 0);" in text
    assert "uniformT        600;" in text and "jouleHeating    true;" in text

    assert not ffn.solvers.mhd.SigmaModel(sigmaCoeffs=7.89e5).is_temperature_dependent
    with pytest.raises(ValueError):
        ffn.solvers.mhd.SigmaModel(sigmaCoeffs=list(range(9)))
    with pytest.raises(TypeError):
        ffn.solvers.mhd.SigmaModel(sigmaCoeffs=True)


def test_mhd_boundary_conditions(tmp_path, monkeypatch):
    import foamlib
    from foamForNuclear import boundaryConditions as bc, fields

    monkeypatch.chdir(tmp_path)
    Pot = fields.Pot(internalField=0, region="fluid")
    Pot.boundaryField = {
        "thin": bc.ThinConductiveWall(cwall=1000),
        "hartmann": bc.IntegralHartmann(sigma_w=1e6, t=0.001),
        "coupled": bc.ElectricallyCoupledMixed(sampleRegion="wallE", samplePatch="wallE_to_fluid"),
    }
    Pot.folder = "0"
    os.makedirs("0/fluid")
    Pot.export_to_openfoam()
    patches = foamlib.FoamFieldFile("0/fluid/Pot").boundary_field
    assert patches["thin"]["type"] == "thinConductiveWall" and patches["thin"]["cwall"] == 1000
    assert patches["hartmann"]["sigma_w"] == 1e6 and patches["hartmann"]["t"] == 0.001
    assert "cwall" not in patches["hartmann"]
    assert patches["coupled"]["Potnbr"] == "Pot" and patches["coupled"]["samplePatch"] == "wallE_to_fluid"

    with pytest.raises(ValueError):
        bc.ThinConductiveWall()                         # no conductance
    with pytest.raises(ValueError):
        bc.ThinConductiveWall(cwall=1, sigma_w=1, t=1)  # both forms
    with pytest.raises(TypeError):
        bc.ThinConductiveWall(cwall=True)
    wall = bc.ThinConductiveWall(cwall=1000)
    wall.cwall = None                                   # entries follow the attributes
    wall.sigma_w, wall.t = 1e6, 0.001
    assert "cwall" not in wall and wall["sigma_w"] == 1e6

    assert not bc.ElectricallyCoupledMixed().is_own_sampling
    with pytest.raises(ValueError):
        bc.ElectricallyCoupledMixed(sampleRegion="wallE")       # samplePatch missing
    with pytest.raises(ValueError):
        bc.ElectricallyCoupledMixed(sampleRegion="w", samplePatch="p", sampleMode="nearestCell")


def test_mhd_coupling_relaxation(tmp_path, monkeypatch):
    import foamlib
    from foamForNuclear import boundaryConditions as bc, fields

    monkeypatch.chdir(tmp_path)
    Pot = fields.Pot(internalField=0, region="fluid")
    Pot.boundaryField = {
        "iqn": bc.ElectricallyCoupledMixed(relaxation="IQN-ILS", maxColumns=20, filterTolerance=0.001),
        "large3D": bc.ElectricallyCoupledMixed(
            relaxation="IQN-ILS", initialRelaxation=0.5, maxColumns=200, reuseSteps=8, freeLevel=True),
        "plain": bc.ElectricallyCoupledMixed(),
    }
    Pot.folder = "0"
    os.makedirs("0/fluid")
    Pot.export_to_openfoam()
    patches = foamlib.FoamFieldFile("0/fluid/Pot").boundary_field
    assert patches["iqn"]["relaxation"] == "IQN-ILS"
    assert patches["iqn"]["maxColumns"] == 20 and patches["iqn"]["filterTolerance"] == 0.001
    for key in ("initialRelaxation", "reuseSteps", "freeLevel"):
        assert key not in patches["iqn"]                         # written only when set
    assert patches["large3D"]["initialRelaxation"] == 0.5 and patches["large3D"]["maxColumns"] == 200
    assert patches["large3D"]["reuseSteps"] == 8 and patches["large3D"]["freeLevel"] is True
    assert "relaxation" not in patches["plain"]                  # default: not written (none)

    coupled = bc.ElectricallyCoupledMixed(relaxation="IQN-ILS", maxColumns=20, reuseSteps=2, freeLevel=False)
    assert coupled["freeLevel"] is False                         # written when set, also false
    coupled.maxColumns = None                                    # entries follow the attributes
    coupled.reuseSteps = None
    coupled.freeLevel = None
    assert not {"maxColumns", "reuseSteps", "freeLevel"} & set(coupled)
    assert coupled["relaxation"] == "IQN-ILS"


def test_mhd_coupling_relaxation_refused():
    from foamForNuclear import boundaryConditions as bc

    # Relaxation none or IQN-ILS only: aitken and its entries are refused
    with pytest.raises(ValueError):
        bc.ElectricallyCoupledMixed(relaxation="aitken")
    with pytest.raises(TypeError):
        bc.ElectricallyCoupledMixed(relaxation="IQN-ILS", minRelaxation=0.1)
    with pytest.raises(TypeError):
        bc.ElectricallyCoupledMixed(relaxation="IQN-ILS", maxRelaxation=10)
    with pytest.raises(ValueError):
        bc.ElectricallyCoupledMixed(relaxation="iqn-ils")        # names are case-sensitive

    # The entries are read only with IQN-ILS: refused without a relaxation and with none (the
    # condition would ignore them, with a warning)
    for entry in ({"initialRelaxation": 0.5}, {"maxColumns": 10}, {"filterTolerance": 0.1},
                  {"reuseSteps": 2}, {"freeLevel": True}, {"freeLevel": False}):
        with pytest.raises(ValueError, match="IQN-ILS"):
            bc.ElectricallyCoupledMixed(**entry)
        with pytest.raises(ValueError, match="IQN-ILS"):
            bc.ElectricallyCoupledMixed(relaxation="none", **entry)
    coupled = bc.ElectricallyCoupledMixed(relaxation="IQN-ILS", freeLevel=True)
    coupled.relaxation = None                                    # checked again at export
    with pytest.raises(ValueError, match="freeLevel"):
        coupled.check()

    # Ranges, as the condition checks them at start-up
    with pytest.raises(ValueError):
        bc.ElectricallyCoupledMixed(relaxation="IQN-ILS", initialRelaxation=0)
    with pytest.raises(ValueError):
        bc.ElectricallyCoupledMixed(relaxation="IQN-ILS", maxColumns=-1)
    for tolerance in (0, 1):
        with pytest.raises(ValueError):
            bc.ElectricallyCoupledMixed(relaxation="IQN-ILS", filterTolerance=tolerance)
    with pytest.raises(ValueError):
        bc.ElectricallyCoupledMixed(relaxation="IQN-ILS", reuseSteps=-1)
    assert bc.ElectricallyCoupledMixed(relaxation="IQN-ILS", maxColumns=0, reuseSteps=0)["reuseSteps"] == 0

    # Types: integers for maxColumns and reuseSteps; no bool for a number (a bool is an int in
    # Python, but the condition cannot read true as a number); only a bool for freeLevel
    for key in ("maxColumns", "reuseSteps"):
        with pytest.raises(TypeError):
            bc.ElectricallyCoupledMixed(relaxation="IQN-ILS", **{key: 2.0})
    for key in ("initialRelaxation", "maxColumns", "filterTolerance", "reuseSteps"):
        for flag in (True, False):
            with pytest.raises(TypeError):
                bc.ElectricallyCoupledMixed(relaxation="IQN-ILS", **{key: flag})
    for value in (1, 0, "true", "yes"):
        with pytest.raises(TypeError):
            bc.ElectricallyCoupledMixed(relaxation="IQN-ILS", freeLevel=value)
    coupled = bc.ElectricallyCoupledMixed(relaxation="IQN-ILS")
    with pytest.raises(TypeError):
        coupled.initialRelaxation = True                         # also on assignment
    with pytest.raises(TypeError):
        coupled.freeLevel = 1


def test_mhd_fvsolution_entries(tmp_path, monkeypatch):
    import foamlib
    from foamForNuclear import solvers

    monkeypatch.chdir(tmp_path)
    fluid = solvers.mhd.OnePhaseMHD(region="fluid")
    fluid.mhdOptions.PotRefPoint = (0, 0.001, 0.005)
    fluid.mhdOptions.PotRefValue = 0
    fluid.mhdOptions.tightPotentialCoupling = True
    fluid.fvSolution.extraDict["PIMPLE"] = fluid.pimpleOptions
    fluid.fvSolution.extraDict["onePhaseMHD"] = fluid.mhdOptions
    fluid.fvSolution.region = "fluid"
    fluid.fvSolution.export_to_openfoam()
    d = foamlib.FoamFile("system/fluid/fvSolution")
    assert list(d["onePhaseMHD", "PotRefPoint"]) == [0, 0.001, 0.005]
    assert d["onePhaseMHD", "tightPotentialCoupling"] is True
    # Default PIMPLE controls: the pressure reference (needed by closed and
    # periodic ducts), no energy equation, none of the onePhase-only options
    assert d["PIMPLE", "pRefCell"] == 0 and d["PIMPLE", "pRefValue"] == 0
    assert d["PIMPLE", "solveEnergy"] is False
    for key in ("pMin", "momentumMode", "minNOuterCorrectors", "solveFluidMechanics"):
        assert key not in d["PIMPLE"]


def test_mhd_pimple_reference_warning(tmp_path, monkeypatch):
    import warnings
    from foamForNuclear import solvers, thermo
    from foamForNuclear.solvers.thermal_hydraulics import PimpleOptions

    monkeypatch.chdir(tmp_path)
    for folder in ("0", "constant", "system"):
        os.makedirs(folder)
    fluid = solvers.mhd.OnePhaseMHD(region="fluid")
    fluid.thermophysicalProperties = thermo.LiquidPolynomial(
        molWeight=207, rho=9402, Cp=192.45, mu=1.8e-3, kappa=14.5)
    fluid.sigma = solvers.mhd.SigmaModel(sigmaCoeffs=7.89e5)
    # The default PIMPLE controls, changed in place (pRefValue 0): no warning
    fluid.pimpleOptions.nCorrectors = 4
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        fluid.export_to_openfoam()
    assert not [w for w in caught if "pRefValue" in str(w.message)]
    # A new PimpleOptions() carries the onePhase defaults, among them pRefValue 1e5
    fluid.pimpleOptions = PimpleOptions()
    with pytest.warns(UserWarning, match="pRefValue is 100000"):
        fluid.export_to_openfoam()


def test_mhd_solvers_checks():
    import foamForNuclear as ffn
    from foamForNuclear import fields, solvers

    # sigma(T) needs a temperature: uniformT, or a T field (e.g. mapped)
    wall = solvers.mhd.ElectricalConduction(
        region="wallE", sigma=solvers.mhd.SigmaModel(sigmaCoeffs=[749550, -591.75]))
    wall.fields += [fields.Pot(internalField=0)]
    with pytest.raises(ValueError, match="sigma depends on T"):
        wall.check()
    wall.uniformT = 600
    wall.check()
    wall.uniformT = None
    wall.fields += [fields.Temperature(internalField=600)]
    wall.check()
    wall.lorentzForce = True
    with pytest.raises(ValueError, match="B0"):
        wall.check()

    with pytest.raises(ValueError):
        solvers.mhd.MHDOptions(PotRefCell=0, PotRefPoint=[0, 0, 0]).check()
    with pytest.raises(ValueError):
        solvers.mhd.MHDOptions(nonOrthCurrentRelaxation=1.5)
    with pytest.raises(ValueError):
        solvers.mhd.MHDOptions(PotRefCell=-1)
    with pytest.raises(TypeError):
        solvers.mhd.MHDOptions(PotRefCell=True)

    # The removed MHD region solver solidConduction is refused, with the recipe
    with pytest.raises(ValueError, match="ElectricalConduction"):
        ffn.solvers.Solver(region="wall", solver="solidConduction")


def test_mhd_coupling_map_method(tmp_path, monkeypatch):
    import foamForNuclear as ffn
    from foamForNuclear import solvers

    monkeypatch.chdir(tmp_path)
    os.makedirs("system")
    thermal = solvers.Offbeat(region="wallTM")
    wall = solvers.mhd.ElectricalConduction(
        region="wallE", sigma=solvers.mhd.SigmaModel(sigmaCoeffs=[749550, -591.75]))
    coupling = ffn.coupling.Coupling(solvers=[thermal, wall])
    coupling.add_field_transfer(thermal, wall, "T", "T", mapMethod="mapNearest")
    coupling.export_to_openfoam()
    import foamlib
    d = foamlib.FoamFile("system/regionsDict")
    assert d["regionSolvers", "Level_0", "wallE"] == "electricalConduction"
    assert d["mappings", "wallE", "wallTM", "mapMethod"] == "mapNearest"
    assert list(d["mappings", "wallE", "wallTM", "sourceFields"]) == ["T"]
    with pytest.raises(ValueError):
        coupling.add_field_transfer(thermal, wall, "T", "T", mapMethod="nearestCell")
    # An alias is stored under the name of its method
    assert ffn.coupling.FieldTransfer(thermal, wall, "T", "T", "nearest").mapMethod == "mapNearest"


def test_offbeat_write_fields_and_fgr(tmp_path, monkeypatch):
    import foamForNuclear as ffn
    from foamForNuclear import solvers

    monkeypatch.chdir(tmp_path)
    thermal = solvers.Offbeat(region="wallTM", writeFields=["T", "Q", "sigma.*", "T.fuel"])
    os.makedirs("constant/wallTM")
    thermal.export_properties_to_openfoam()
    text = open("constant/wallTM/thermoMechanicalProperties").read()
    # A regular expression is quoted, a literal name is not
    assert 'writeFields     (T Q "sigma.*" T.fuel);' in text
    with pytest.raises(ValueError):
        thermal.writeFields = []

    fgr = ffn.functions.FGR(name="fgr", region="fuelBehaviourRegion", fgrM3=True)
    assert "region          fuelBehaviourRegion;" in repr(fgr) and "fgrM3           true;" in repr(fgr)
    fgr.fgrM3 = None                                    # entries follow the attributes
    assert "fgrM3" not in repr(fgr)

    conductivity = ffn.offbeat_lib.materials.properties.conductivity.Polynomial(coeffs=[22, 0.0105])
    assert conductivity.TYPE == "polynomial" and conductivity.T0 == 0


def test_offbeat_polynomial_coeffs():
    from foamForNuclear.offbeat_lib.materials import properties

    for prop in (properties.conductivity, properties.density, properties.emissivity,
                 properties.heat_capacity, properties.poisson_ratio, properties.young_modulus):
        model = prop.Polynomial(coeffs=[22, 0.0105], T0=273.15)
        assert "coeffs           (22 0.0105);" in repr(model) and "T0              273.15;" in repr(model)
        assert list(prop.Polynomial(coeffs=5).coeffs) == [5]        # one number: a constant


def test_temperature_coupled_baffle_mixed(tmp_path, monkeypatch):
    import foamlib
    from foamForNuclear import boundaryConditions as bc, fields

    monkeypatch.chdir(tmp_path)
    T = fields.Temperature(internalField=600, region="wallTM")
    T.boundaryField = {
        "fluidSide": bc.TurbulentTemperatureCoupledBaffleMixed(value=600),
        "wallSide": bc.TurbulentTemperatureCoupledBaffleMixed(value=600, kappaMethod="lookup", kappa="k"),
        "layered": bc.TurbulentTemperatureCoupledBaffleMixed(
            value=600, kappaMethod="solidThermo", thicknessLayers=[1e-3, 2e-3], kappaLayers=[1.5, 20]),
        "digits": bc.TurbulentTemperatureCoupledBaffleMixed(
            value=600, thicknessLayers=[1.2345678e-3], kappaLayers=[16.123456789]),
    }
    T.folder = "0"
    os.makedirs("0/wallTM")
    T.export_to_openfoam()
    patches = foamlib.FoamFieldFile("0/wallTM/T").boundary_field
    for name in ("fluidSide", "wallSide", "layered"):
        assert patches[name]["type"] == "compressible::turbulentTemperatureCoupledBaffleMixed"
        assert patches[name]["Tnbr"] == "T" and patches[name]["value"] == 600
    assert patches["fluidSide"]["kappaMethod"] == "fluidThermo" and "kappa" not in patches["fluidSide"]
    assert patches["wallSide"]["kappaMethod"] == "lookup" and patches["wallSide"]["kappa"] == "k"
    assert list(patches["layered"]["thicknessLayers"]) == [1e-3, 2e-3]
    assert list(patches["layered"]["kappaLayers"]) == [1.5, 20]
    # The layers are written with all their digits
    assert list(patches["digits"]["thicknessLayers"]) == [1.2345678e-3]
    assert list(patches["digits"]["kappaLayers"]) == [16.123456789]

    with pytest.raises(ValueError, match="kappa"):
        bc.TurbulentTemperatureCoupledBaffleMixed(value=600, kappaMethod="lookup")
    with pytest.raises(ValueError, match="one conductivity per layer"):
        bc.TurbulentTemperatureCoupledBaffleMixed(value=600, thicknessLayers=[1e-3])
    with pytest.raises(ValueError, match="one conductivity per layer"):
        bc.TurbulentTemperatureCoupledBaffleMixed(value=600, thicknessLayers=[1e-3], kappaLayers=[1, 2])
    with pytest.raises(ValueError):
        bc.TurbulentTemperatureCoupledBaffleMixed(value=600, thicknessLayers=[-1e-3], kappaLayers=[1])
    with pytest.raises(ValueError):
        bc.TurbulentTemperatureCoupledBaffleMixed(value=600, kappaMethod="conduction")
    with pytest.raises(TypeError):
        bc.TurbulentTemperatureCoupledBaffleMixed(value=600, Tnbr=1)


def test_vol_field_value_whole_mesh():
    from foamForNuclear import functions

    # regionType all: the whole mesh, no cell-zone name
    fo = functions.VolFieldValue(name="power", fields=["Q"], operation="volIntegrate",
                                 region="wallTM", regionType="all")
    text = repr(fo)
    assert "regionType      all;" in text and "operation       volIntegrate;" in text
    assert not any(line.split()[:1] == ["name"] for line in text.splitlines())
    assert fo.regionName is None
    # A cell zone needs its name
    fo = functions.VolFieldValue(name="avg", fields=["T"], operation="volAverage", regionName="fuel")
    assert "name            fuel;" in repr(fo)
    with pytest.raises(ValueError, match="regionName"):
        functions.VolFieldValue(name="avg", fields=["T"], operation="volAverage")
