"""
compactTRISO tutorial
=====================
Two-scale cylindrical compact + TRISO FP-diffusion demonstrator.

Compact macro-mesh (compact_0): solid cylinder, thermal-only (no mechanics).
Micro-mesh per TRISO (triso_k):  1D sphere, thermal + Cs FP diffusion.

Coupling:
  T compact → TRISO outer BC via mappedFixedValue (nearestCell)
  Cs flux from TRISOs → compact Cs source term

The compact Cs PDE (∂N_Cs/∂t - ∇·(D_graph ∇N_Cs) = S_TRISO) is solved
inside the offbeatCompactTRISO application; the compact solver only handles
the thermal field.

At failure events a random subset of intact TRISO groups is spawned as
"failed_triso_k" regions.  Pre-place constant/failed_triso_k/solverDict
(e.g. with high D_SiC) before running for realistic failure physics.

Directory layout produced by build_case():
    compactTRISO/
        system/controlDict
        system/compact_0/{fvSchemes,fvSolution}
        system/triso_k/{fvSchemes,fvSolution}
        constant/couplingDict
        constant/compact_0/{solverDict,polyMesh/blockMeshDict}
        constant/triso_k/{solverDict,polyMesh/blockMeshDict}
        0/compact_0/{T,N_Cs}
        0/triso_k/{T,N_Cs}
        Allrun

Pre-processing (via run.py):
    python run.py --cores N
"""

import math
import os
import random
import shutil
from copy import copy

from foamForNuclear import mesh, fields, boundaryConditions as bc, offbeat_lib as offbeat
from foamForNuclear.case import Case
from foamForNuclear.common import Table
from foamForNuclear.control import ControlDictOffbeat
from foamForNuclear.functions import FpRelease
from foamForNuclear.offbeat_lib import materials, element_transport as et
from foamForNuclear.offbeat_lib.element_transport import diffCoef_models as dm, yield_models as ym
from foamForNuclear.offbeat_lib.materials.models import ActinideDict
from foamForNuclear.solvers.offbeat import Offbeat


# ─── TRISO geometry ───────────────────────────────────────────────────────────

um = 1e-6

TRISO_LAYERS = [           # (name, outer_radius_μm, n_radial_cells)
    ("Kernel", 272,  5),
    ("Buffer", 369,  8),
    ("IPyC",   402,  5),
    ("SiC",    436,  5),
    ("OPyC",   475,  5),
]
R_TRISO  = 475e-6                               # m — TRISO outer radius
V_TRISO  = (4.0/3.0) * math.pi * R_TRISO**3
V_KERNEL = (4.0/3.0) * math.pi * (272e-6)**3

# ─── Compact geometry ─────────────────────────────────────────────────────────

COMPACT_RI         = 5.0e-3  # m — compact inner (coolant hole) radius
COMPACT_RO         = 13e-3   # m — compact outer radius
COMPACT_L          = 39e-3   # m — compact length
COMPACT_NR         = 5      # radial cells
COMPACT_NZ         = 10      # axial cells
COMPACT_WEDGE_DEG  = 0.5     # wedge angle [°] — must match rod_2d_rz default

ETA_TF    = 0.06           # TRISO packing fraction


# ─── Irradiation history (HRB-22 ACT 3 conditions) ──────────────────────────
#
#  Phase 1 — constant irradiation: 88.9 efpd (≈ 2134 h) at 1031°C (time/vol average).
#             Burn-up: 4.8 % FIMA; fast fluence: 2.1×10²⁵ n/m² (E > 0.1 MeV).
#  Phase 2 — stepped heating: 20°C (0.8 h) → ramp to 1650°C (5.4 h) → ramp to 1700°C (0.8 h)
#             → hold at 1700°C for 270 h.  Total heating: 277 h.
#
#  Note on failures: ACT 3 used 25 unbonded particles and detected zero SiC failures
#  (only diffusive Cs release, R/B(Kr) ≈ 3.86×10⁻⁴).  ACT 4 (1800°C) detected 1 failure.
#  The failure_events default (1 particle) is a hypothetical minimum for sensitivity
#  demonstration — not a measured observation for these exact conditions.

EFPD_IRRAD      = 88.9
T_IRRAD_END     = EFPD_IRRAD * 86400           # 7_680_960 s ≈ 2134 h
TARGET_FIMA     = 0.048                         # 4.8 % FIMA

T_IRRAD_K       = 1031.0 + 273.15              # 1304.15 K — time/volume-averaged temperature

# Heating step definitions
_T_ROOM         = 293.15                        # K — 20°C
_T_HEAT_1       = 1923.15                       # K — 1650°C
_T_HEAT_2       = 1973.15                       # K — 1700°C (final hold)
_DT_HOLD_ROOM   = 0.8  * 3600                   # s
_DT_RAMP_1      = 5.4  * 3600                   # s — ramp to 1650°C
_DT_RAMP_2      = 0.8  * 3600                   # s — ramp to 1700°C
_DT_HOLD_1700   = 270  * 3600                   # s — hold at 1700°C

T_HEAT_DURATION   = _DT_HOLD_ROOM + _DT_RAMP_1 + _DT_RAMP_2 + _DT_HOLD_1700  # 277 h
T_HEAT_END        = T_IRRAD_END + T_HEAT_DURATION
T_HOLD_1700_START = T_IRRAD_END + _DT_HOLD_ROOM + _DT_RAMP_1 + _DT_RAMP_2  # start of 1700°C hold

# Power is on only during irradiation (drops to 0 at the heating transition)
_T_POWER_OFF    = T_IRRAD_END + 3600           # 1-h ramp step
_TIME_PTS_PWR   = [0, T_IRRAD_END, _T_POWER_OFF, T_HEAT_END]

# VHGR in kernel for TARGET_FIMA in T_IRRAD_END seconds
_M_UO2        = 0.270      # kg/mol
_N_A          = 6.022e23   # /mol
_E_FISSION    = 3.2e-11    # J/fission
_RHO_TD       = 10960.0    # kg/m³ (UO2 theoretical density)
_DENSITY_FRAC = 0.95
_N_f = _RHO_TD * _DENSITY_FRAC * _N_A / _M_UO2   # UO2 atoms/m³
VHGR_KERN    = TARGET_FIMA * _N_f * _E_FISSION / T_IRRAD_END   # W/m³ in kernel

# Smeared power in compact (power-consistency with kernel VHGR)
VHGR_COMP    = VHGR_KERN * ETA_TF * (V_KERNEL / V_TRISO)  # W/m³ in compact

# Fast flux rate to accumulate 2.1×10²¹ n/cm² (= 2.1×10²⁵ n/m², E > 0.1 MeV) during irradiation
FAST_FLUX_RATE = 2.1e21 / T_IRRAD_END         # n/cm²/s


def _T_table() -> list[list[float]]:
    """Compact outer T: constant irradiation at 1031°C, then Case 7a stepped heating."""
    t0 = T_IRRAD_END
    return [
        [0,                                                     T_IRRAD_K],
        [t0,                                                    T_IRRAD_K],
        [t0 + 1,                                                _T_ROOM],
        [t0 + _DT_HOLD_ROOM,                                    _T_ROOM],
        [t0 + _DT_HOLD_ROOM + _DT_RAMP_1,                      _T_HEAT_1],
        [t0 + _DT_HOLD_ROOM + _DT_RAMP_1 + _DT_RAMP_2,         _T_HEAT_2],
        [T_HEAT_END,                                            _T_HEAT_2],
    ]

# ─── Material properties ──────────────────────────────────────────────────────

_MATRIX = dict(
    density=1850.0, conductivity=30.0, heatCapacity=710.0,
    emissivity=0.85, YoungModulus=10e9, PoissonRatio=0.2, thermalExpansion=1e-6,
)

_TRISO_MAT = {
    "Buffer": dict(
        density=1050.0, conductivity=0.5, heatCapacity=720.0,
        emissivity=0.85, YoungModulus=1e9, PoissonRatio=0.2, thermalExpansion=3e-6,
    ),
    "IPyC": dict(
        density=1900.0, conductivity=4.0, heatCapacity=720.0,
        emissivity=0.85, YoungModulus=380e9, PoissonRatio=0.2, thermalExpansion=4.5e-6,
    ),
    "SiC": dict(
        density=3200.0, conductivity=15.0, heatCapacity=750.0,
        emissivity=0.9, YoungModulus=400e9, PoissonRatio=0.17, thermalExpansion=4.4e-6,
    ),
    "OPyC": dict(
        density=1900.0, conductivity=4.0, heatCapacity=720.0,
        emissivity=0.85, YoungModulus=380e9, PoissonRatio=0.2, thermalExpansion=4.5e-6,
    ),
}

# ─── FP: Cs diffusion ─────────────────────────────────────────────────────────

_D_FAILED = 1e-6    # m²/s — all coating barriers collapsed; >> intact Buffer (1e-8) and SiC (1e-17)

def _cs_fp():
    return et.FissionProduct(
        yieldModel=ym.EnrichmentDependent(yieldLEU=0.14, yieldHEU=0.16),
        diffusionCoefficient={
            "Kernel":    dm.DoubleArrhenius(d1=5.6e-8, q1=209e3, d2=5.2e-4, q2=362e3),
            "Buffer":    dm.SingleArrhenius(d1=1e-8, q1=0.0),
            "IPyC|OPyC": dm.PyCArrhenius(),
            "SiC":       dm.SiCArrhenius(),
        },
    )

def _failed_cs_fp():
    """All coating barriers collapsed — use a large constant D everywhere."""
    return et.FissionProduct(
        yieldModel=ym.EnrichmentDependent(yieldLEU=0.14, yieldHEU=0.16),
        diffusionCoefficient={
            "Kernel":    dm.DoubleArrhenius(d1=5.6e-8, q1=209e3, d2=5.2e-4, q2=362e3),
            "Buffer":    dm.SingleArrhenius(d1=_D_FAILED, q1=0.0),
            "IPyC|OPyC": dm.SingleArrhenius(d1=_D_FAILED, q1=0.0),
            "SiC":       dm.SingleArrhenius(d1=_D_FAILED, q1=0.0),
        },
    )


# ─── Compact cell centres (arithmetic mean — valid inside each cell) ──────────

def _compact_centres() -> list[tuple[float, float]]:
    """Return (r, z) positions of each compact cell centre."""
    dr = (COMPACT_RO - COMPACT_RI) / COMPACT_NR
    dz = COMPACT_L / COMPACT_NZ
    centres = []
    for ir in range(COMPACT_NR):
        for iz in range(COMPACT_NZ):
            centres.append((COMPACT_RI + (ir + 0.5) * dr, (iz + 0.5) * dz))
    return centres


# ─── Solver builders ──────────────────────────────────────────────────────────

def _compact_solver() -> Offbeat:
    compact_mesh = mesh.rod_2d_rz(
        fuel_ri=COMPACT_RI,
        fuel_ro=COMPACT_RO,
        fuel_length=COMPACT_L,
        fuel_nr=COMPACT_NR,
        fuel_nz=COMPACT_NZ,
        layout="fuel_only",
    )

    T = fields.Temperature(
        internalField=T_IRRAD_K,
        boundaryField=dict(
            fuelInner=bc.ZeroGradient(),
            fuelOuter=bc.UniformFixedValue(uniformValue=Table(_T_table())),
            fuelBottom=bc.ZeroGradient(),
            fuelTop=bc.ZeroGradient(),
        ),
    )

    # N_Cs is managed by the compact FpDiffusion transport solver.
    # Both inner and outer surfaces are perfect Cs sinks (released to coolant).
    N_Cs = fields.Field(
        name="N_Cs",
        dimensions=fields.Dimension(moles=1, length=-3),
        internalField=0.0,
        boundaryField=dict(
            fuelInner=bc.FixedValue(value=0.0),
            fuelOuter=bc.FixedValue(value=0.0),
            fuelBottom=bc.ZeroGradient(),
            fuelTop=bc.ZeroGradient(),
        ),
    )

    solver = Offbeat(
        region="compact_0",
        solver="offbeat",
        mesh=compact_mesh,
        thermalSolver=offbeat.thermal_solver.SolidConduction(),
        heatSource=offbeat.heat_source.TimeDependentVhgr(
            timePoints=_TIME_PTS_PWR,
            vhgr=[VHGR_COMP, VHGR_COMP, 0.0, 0.0],
            materials=["fuel"],
        ),
        # Cs FP transport in the graphite matrix.  Zero fission yield — the
        # source term comes entirely from the TRISO Cs release aggregated by
        # the app into the registered field "extSrc_N_Cs".
        elementTransportSolver=et.FpDiffusion(
            outerPatches=["fuelOuter", "fuelInner"],
            fissionProducts={
                "Cs": et.FissionProduct(
                    yieldModel=ym.Constant(yield_=0.0),
                    diffusionCoefficient={
                        "fuel": dm.GraphiteArrhenius(),
                    },
                ),
            },
        ),
        materials=[materials.Constant("fuel", **_MATRIX)],
    )
    solver.fields += [T, N_Cs]

    # fvSolution entry for N_Cs (used by the FpDiffusion fvScalarMatrix inside
    # extendedThermoMechanics; copy settings from T as a reasonable default).
    if "T" in solver.fvSolution.solvers:
        solver.fvSolution.solvers["N_.*"] = copy(solver.fvSolution.solvers["T"])
        solver.stressAnalysis.maxOuterIter = 3

    return solver


def _triso_solver(k: int) -> Offbeat:
    triso_mesh = mesh.sphere_1d(
        wedge_angle=0.25,
        scale=um,
        inner_radius=0.0,
        layers=TRISO_LAYERS,
        sample_region="compact_0",
    )

    # Outer T: fixedValue, updated each coupling step by the app (offbeatCompactTRISO)
    # via an explicit reduce before the parRun=false TRISO solve block.
    # mappedFixedValue cannot be used: mapDistributeBase::distribute() disables
    # all inter-proc paths when parRun=false, returning 0 K even for co-located cells.
    T = fields.Temperature(
        internalField=T_IRRAD_K,
        boundaryField=dict(
            outer=bc.FixedValue(value=T_IRRAD_K),
        ),
    )

    N_Cs = fields.Field(
        name="N_Cs",
        dimensions=fields.Dimension(moles=1, length=-3),
        internalField=0.0,
        boundaryField=dict(outer=bc.FixedValue(value=0.0)),
    )

    solver = Offbeat(
        region=f"triso_{k}",
        solver="offbeat",
        mesh=triso_mesh,
        thermalSolver=offbeat.thermal_solver.SolidConduction(),
        heatSource=offbeat.heat_source.TimeDependentVhgr(
            timePoints=_TIME_PTS_PWR,
            vhgr=[VHGR_KERN, VHGR_KERN, 0.0, 0.0],
            materials=["Kernel"],
        ),
        burnup=offbeat.burnup.FromPower(),
        fastFlux=offbeat.fast_flux.TimeDependentAxialProfile(
            timePoints=_TIME_PTS_PWR,
            fastFlux=[FAST_FLUX_RATE, FAST_FLUX_RATE, 0.0, 0.0],
            materials=[layer[0] for layer in TRISO_LAYERS],
        ),
        elementTransportSolver=et.FpDiffusion(
            fissionProducts={"Cs": _cs_fp()},
        ),
        materials=[
            materials.UO2(
                name="Kernel",
                enrichment=0.19,
                rGrain=6e-6,
                densityFraction=0.95,
                theoreticalDensity=10960.0,
                isotopes={
                    "U": ActinideDict(
                        ratioOverMetal=1.0,
                        massNumbers=[235, 238],
                        weightFractions=[0.19, 0.81],
                    )
                },
            ),
            *[
                materials.Constant(name, **_TRISO_MAT[name])
                for name in ("Buffer", "IPyC", "SiC", "OPyC")
            ],
        ],
    )
    solver.fields += [T, N_Cs]

    solver.stressAnalysis.maxOuterIter = 3

    return solver


def _failed_triso_solver(k: int) -> Offbeat:
    """Identical to _triso_solver but with all coating diffusion barriers collapsed."""
    triso_mesh = mesh.sphere_1d(
        wedge_angle=0.25,
        scale=um,
        inner_radius=0.0,
        layers=TRISO_LAYERS,
        sample_region="compact_0",
    )
    solver = Offbeat(
        region=f"failed_triso_{k}",
        solver="offbeat",
        mesh=triso_mesh,
        thermalSolver=offbeat.thermal_solver.SolidConduction(),
        heatSource=offbeat.heat_source.TimeDependentVhgr(
            timePoints=_TIME_PTS_PWR,
            vhgr=[VHGR_KERN, VHGR_KERN, 0.0, 0.0],
            materials=["Kernel"],
        ),
        burnup=offbeat.burnup.FromPower(),
        fastFlux=offbeat.fast_flux.TimeDependentAxialProfile(
            timePoints=_TIME_PTS_PWR,
            fastFlux=[FAST_FLUX_RATE, FAST_FLUX_RATE, 0.0, 0.0],
            materials=[layer[0] for layer in TRISO_LAYERS],
        ),
        elementTransportSolver=et.FpDiffusion(
            fissionProducts={"Cs": _failed_cs_fp()},
        ),
        materials=[
            materials.UO2(
                name="Kernel",
                enrichment=0.19,
                rGrain=6e-6,
                densityFraction=0.95,
                theoreticalDensity=10960.0,
                isotopes={
                    "U": ActinideDict(
                        ratioOverMetal=1.0,
                        massNumbers=[235, 238],
                        weightFractions=[0.19, 0.81],
                    )
                },
            ),
            *[
                materials.Constant(name, **_TRISO_MAT[name])
                for name in ("Buffer", "IPyC", "SiC", "OPyC")
            ],
        ],
    )
    return solver


# ─── Auxiliary file writers ───────────────────────────────────────────────────

def _nreal_per_group(centres: list[tuple[float, float]]) -> list[float]:
    """N_real for each TRISO group, computed from the full 360° annular ring volume.

    The compact mesh is a wedge slice, so compactMesh.V() would give a tiny
    fraction of the true cell volume.  Writing the correct values here lets the
    C++ app read them directly from couplingDict instead of inferring from the
    wedge cell volumes.
    """
    dr = (COMPACT_RO - COMPACT_RI) / COMPACT_NR
    dz = COMPACT_L / COMPACT_NZ
    result = []
    for r, z in centres:
        r_inner = r - 0.5 * dr
        r_outer = r + 0.5 * dr
        v_ring = math.pi * (r_outer**2 - r_inner**2) * dz  # full 360° ring volume
        result.append(ETA_TF * v_ring / V_TRISO)
    return result


def _write_coupling_dict(
    case_folder: str,
    n_triso: int,
    centres: list[tuple[float, float]],
    failure_events: list[tuple[int, float]],
    random_seed: int | None = 42,
) -> None:
    path = os.path.join(case_folder, "constant", "couplingDict")
    os.makedirs(os.path.dirname(path), exist_ok=True)

    regions  = " ".join(f"triso_{k}" for k in range(n_triso))
    f_times  = " ".join(str(t) for _, t in failure_events)
    f_counts = " ".join(str(c) for c, _ in failure_events)
    # 3-D positions (x=r, y=0, z) matching the transformPoints translate vectors
    positions = " ".join(f"({r:.6g} 0 {z:.6g})" for r, z in centres)
    nreal_list = _nreal_per_group(centres)
    nreal_str  = " ".join(f"{n:.4g}" for n in nreal_list)

    with open(path, "w") as f:
        f.write(
            "FoamFile\n{\n"
            "    version  2.0;\n"
            "    format   ascii;\n"
            "    class    dictionary;\n"
            "    object   couplingDict;\n"
            "}\n\n"
        )
        f.write(f"macroRegion     compact_0;\n")
        f.write(f"trisoRegions    ( {regions} );\n\n")
        f.write(f"packingFraction {ETA_TF};\n")
        f.write(f"R_TRISO_outer   {R_TRISO};\n")
        # Per-group N_real from full cylinder geometry (C++ reads this directly
        # to avoid the wedge-mesh volume scaling ambiguity).
        f.write(f"nRealPerGroup   ( {nreal_str} );\n\n")
        f.write(f"trisoPositions  ( {positions} );\n\n")
        f.write(f"compactWedgeAngleDeg {COMPACT_WEDGE_DEG};\n")
        f.write( "D_SiC_Cs        1e-16;\n")
        f.write( "nCouplingIter   1;\n\n")
        # Physics params for global FGR computation in the app
        f.write(f"yieldCs         0.145;\n")     # average Cs fission yield [atoms/fission]
        f.write(f"R_kernel        {TRISO_LAYERS[0][1]*1e-6:.6g};\n")  # kernel outer radius [m]
        f.write(f"VHGR_kernel     {VHGR_KERN:.6g};\n")  # kernel volumetric heat rate [W/m³]
        f.write(f"E_fission       {_E_FISSION:.6g};\n")  # energy per fission [J]
        if failure_events:
            f.write(f"\nfailureTimes    ( {f_times} );\n")
            f.write(f"failureCounts   ( {f_counts} );\n")
            seed = random_seed if random_seed is not None else random.randrange(2**31)
            f.write(f"randomSeed      {seed};\n")


def _foam_header(class_name: str, object_name: str) -> str:
    return (
        "FoamFile\n{\n"
        "    version     2.0;\n"
        "    format      ascii;\n"
        f"    class       {class_name};\n"
        f"    object      {object_name};\n"
        "}\n"
        "// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //\n\n"
    )


def _write_decomposition_data(path: str, n_cells: int, rank: int) -> None:
    _write_decomposition_data_list(path, [rank] * n_cells)


def _write_decomposition_data_list(path: str, proc_list: list) -> None:
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write(_foam_header("labelList", "decompositionData"))
        f.write(f"{len(proc_list)}\n(\n    ")
        f.write(" ".join(str(p) for p in proc_list))
        f.write("\n)\n\n// ************************************************************************* //\n")


def write_parallel_decomposition(case_folder: str, n_cores: int) -> None:
    """
    Write a single system/decomposeParDict (with per-region entries) and one
    decompositionData file per TRISO group and for the compact.

    Strategy (co-located z-strip decomposition)
    --------------------------------------------
    - compact_0 : manual, z-strip — all compact cells at axial layer iz go to
      proc = iz * n_cores // COMPACT_NZ.  Cells are geographically contiguous
      (each proc owns a rectangular axial slab).
    - triso_k   : pinned to the same proc as the compact cell at its (ir, iz)
      position — iz = k % COMPACT_NZ, proc = iz * n_cores // COMPACT_NZ.
      This guarantees mappedFixedValue on the TRISO outer patch samples a local
      compact cell, so mapDistribute uses only local copies even with parRun=false.
    Requires n_cores ≤ COMPACT_NZ.

    Call this after build_case(), then run::

        decomposePar -case <case_folder> -allRegions
        mpirun -np <n_cores> offbeatCompactTRISO -parallel -case <case_folder>
    """
    n_triso       = COMPACT_NR * COMPACT_NZ
    n_cells_triso = sum(n for _, _, n in TRISO_LAYERS)   # 5+8+5+5+5 = 28

    if n_cores > COMPACT_NZ:
        raise ValueError(
            f"n_cores ({n_cores}) > COMPACT_NZ ({COMPACT_NZ}): "
            "z-strip decomposition requires n_cores ≤ number of axial cells."
        )

    def _proc_for_iz(iz: int) -> int:
        """Z-strip: all cells at axial layer iz go to the same proc."""
        return iz * n_cores // COMPACT_NZ

    # Compact co-located decomposition: z-strip so each proc owns a contiguous
    # axial slab of compact cells + the TRISOs within it.
    # blockMesh cell ordering: cell_idx = ir + COMPACT_NR*iz (r is i-direction).
    compact_decomp = [0] * n_triso
    for cell_idx in range(n_triso):
        iz = cell_idx // COMPACT_NR
        compact_decomp[cell_idx] = _proc_for_iz(iz)
    _write_decomposition_data_list(
        os.path.join(case_folder, "constant", "compact_0_decomp"),
        compact_decomp,
    )

    # One decompositionData file per TRISO — pinned to the proc that owns its iz.
    # TRISO k = ir*COMPACT_NZ + iz  →  iz = k % COMPACT_NZ.
    for k in range(n_triso):
        iz = k % COMPACT_NZ
        _write_decomposition_data(
            os.path.join(case_folder, "constant", f"triso_{k}_decomp"),
            n_cells_triso,
            rank=_proc_for_iz(iz),
        )

    # Single system/decomposeParDict with explicit per-region entries
    dict_path = os.path.join(case_folder, "system", "decomposeParDict")
    os.makedirs(os.path.dirname(dict_path), exist_ok=True)
    with open(dict_path, "w") as f:
        f.write(_foam_header("dictionary", "decomposeParDict"))
        f.write(f"numberOfSubdomains  {n_cores};\n\n")
        f.write( "method              scotch;\n\n")
        f.write( "regions\n{\n")

        # compact_0: manual, co-located with TRISOs
        f.write( "    compact_0\n    {\n")
        f.write(f"        numberOfSubdomains  {n_cores};\n")
        f.write( "        method              manual;\n")
        f.write( "        manualCoeffs\n        {\n")
        f.write( '            dataFile    "../compact_0_decomp";\n')
        f.write( "        }\n")
        f.write( "    }\n\n")

        # triso_k: manual, each pinned to its own rank
        for k in range(n_triso):
            f.write(f"    triso_{k}\n    {{\n")
            f.write(f"        numberOfSubdomains  {n_cores};\n")
            f.write( "        method              manual;\n")
            f.write( "        manualCoeffs\n        {\n")
            f.write(f'            dataFile    "../triso_{k}_decomp";\n')
            f.write( "        }\n")
            f.write( "    }\n\n")

        f.write("}\n\n")
        f.write("// ************************************************************************* //\n")

    print(f"Parallel decomposition files written for {n_cores} cores.")
    print(f"  TRISOs per core : {n_triso} / {n_cores} = {n_triso // n_cores}"
          f" (+ {n_triso % n_cores} remainder)")
    print(f"  Next steps:")
    print(f"    decomposePar -case {case_folder} -allRegions")
    print(f"    mpirun -np {n_cores} offbeatCompactTRISO -parallel -case {case_folder}")


def _write_allrun(case_folder: str, centres: list[tuple[float, float]]) -> None:
    path = os.path.join(case_folder, "Allrun")
    lines = ["#!/bin/bash\n", "cd ${0%/*} || exit 1\n\n"]
    lines.append("blockMesh -region compact_0\n")
    for k, (r_k, z_k) in enumerate(centres):
        lines.append(f"blockMesh -region triso_{k}\n")
        # Translate TRISO mesh to its compact cell centre so mappedFixedValue
        # nearestCell sampling and compactMesh.findCell() work correctly.
        lines.append(
            f'transformPoints -translate "({r_k:.6g} 0 {z_k:.6g})" -region triso_{k}\n'
        )
    with open(path, "w") as f:
        f.writelines(lines)
    os.chmod(path, 0o755)


# ─── Main case builder ────────────────────────────────────────────────────────

def build_case(
    case_folder: str = "compactTRISO",
    failure_events: list[tuple[int, float]] = ((1, T_IRRAD_END + _DT_HOLD_ROOM + _DT_RAMP_1 + _DT_RAMP_2),),
    n_cores: int = 1,
    random_seed: int | None = None,
) -> None:
    """
    Build and export the compactTRISO demonstration case.

    Parameters
    ----------
    case_folder : str
        Output directory.
    failure_events : list of (nRealFailed, time_s)
        Each entry triggers the random failure of ``nRealFailed`` real TRISO
        particles at simulation time ``time_s`` [s].  Default: 500 real particles
        fail 30 h into the heating phase (thermal shock / creep failure under 1600°C).
    n_cores : int
        Number of MPI ranks.  If > 1, writes system/decomposeParDict and
        constant/triso_k_decomp files for parallel decomposition.
    random_seed : int or None
        Seed for the TRISO failure group selection.  None (default) picks a
        random seed at build time so each run draws a different spatial pattern.
        Pass an integer for reproducible results.
    """
    n_triso = COMPACT_NR * COMPACT_NZ
    centres = _compact_centres()

    settings = ControlDictOffbeat(
        application="offbeatCompactTRISO",
        endTime=T_HEAT_END,
        deltaT=3600.0,
        writeControl="runTime",
        writeInterval=T_IRRAD_END / 100,                # 10 field snapshots during irradiation
        adjustableTimeStep=True,
        maxDeltaT=86400.0,               # 1 efpd max step
        minDeltaT=1.0,
        maxRelativeDeltaTIncrease=1.5
    )

    case = Case(case_folder, settings=settings)
    case.add_solver(_compact_solver())

    # Compact FpRelease: auto-detects fpRelease_Cs (compact transport efficiency)
    # AND fpRelease_TotalCs (global FGR) registered by the app on the compact mesh.
    fo_compact = FpRelease(name="fpRelease_compact", region="compact_0",
                           writeControl="timeStep", writeInterval=1)
    fo_compact["region"] = "compact_0"
    case.add_function_object(fo_compact)

    for k in range(n_triso):
        case.add_solver(_triso_solver(k))
        fo = FpRelease(name=f"fpRelease_triso_{k}", region=f"triso_{k}",
                       writeControl="timeStep", writeInterval=1)
        fo["region"] = f"triso_{k}"   # slots=True on FpRelease prevents parent property setter
        case.add_function_object(fo)

    case.export_to_openfoam()
    _write_coupling_dict(case_folder, n_triso, centres, failure_events, random_seed)
    _write_allrun(case_folder, centres)

    # Pre-place failed solverDicts for all TRISO groups.
    # spawnFailed() uses these if present, giving failed TRISOs high D everywhere.
    prev_cwd = os.getcwd()
    os.chdir(case_folder)
    for k in range(n_triso):
        failed_region = f"failed_triso_{k}"
        os.makedirs(f"constant/{failed_region}", exist_ok=True)
        solver = _failed_triso_solver(k)
        solver.region = failed_region
        solver.export_properties_to_openfoam()
    os.chdir(prev_cwd)

    print(f"\nCase '{case_folder}' exported.")
    print(
        f"  Compact: {COMPACT_NR}×{COMPACT_NZ} cells, "
        f"ri={COMPACT_RI*1e3:.1f} mm, ro={COMPACT_RO*1e3:.1f} mm, L={COMPACT_L*1e3:.0f} mm"
    )
    v_cell = math.pi * (COMPACT_RO**2 - COMPACT_RI**2) / COMPACT_NR * COMPACT_L / COMPACT_NZ
    n_real = ETA_TF * v_cell / V_TRISO
    print(f"  {n_triso} TRISO groups (N_real ≈ {n_real:.0f} each):")
    for k, (r, z) in enumerate(centres):
        print(f"    triso_{k}  r={r*1e3:.2f} mm  z={z*1e3:.1f} mm")
    print(
        f"  History: {EFPD_IRRAD} efpd ({T_IRRAD_END/3600:.0f} h) at {T_IRRAD_K-273.15:.0f}°C"
        f", {TARGET_FIMA*100:.1f}% FIMA"
        f" + {T_HEAT_DURATION/3600:.0f} h stepped heating (20°C → 1650°C → 1700°C)"
    )
    if failure_events:
        for c, t in failure_events:
            efpd_eq = t / 86400
            print(f"  Failure: {c} real particles at t={t:.2e} s ({efpd_eq:.0f} efpd)")
    if n_cores > 1:
        write_parallel_decomposition(case_folder, n_cores)

    print("\nNext steps:")
    if n_cores > 1:
        print(f"  decomposePar -case {case_folder} -allRegions")
        print(f"  mpirun -np {n_cores} offbeatCompactTRISO -parallel -case {case_folder}")
    else:
        print("  ./Allrun")


def test_parallel_decomposition(n_cores: int = 10) -> None:
    """
    Smoke-test write_parallel_decomposition without a full case build.

    Creates a bare directory structure, calls write_parallel_decomposition,
    then checks file count, cell count, and rank assignment.
    """
    import re
    import tempfile

    n_triso       = COMPACT_NR * COMPACT_NZ
    n_cells_triso = sum(n for _, _, n in TRISO_LAYERS)

    with tempfile.TemporaryDirectory() as tmp:
        # Minimal skeleton: just the directories the writer needs
        os.makedirs(os.path.join(tmp, "system"), exist_ok=True)
        os.makedirs(os.path.join(tmp, "constant"), exist_ok=True)

        write_parallel_decomposition(tmp, n_cores)

        errors = []

        # single top-level decomposeParDict
        cp = os.path.join(tmp, "system", "decomposeParDict")
        if not os.path.exists(cp):
            errors.append("missing system/decomposeParDict")
        else:
            with open(cp) as f:
                top = f.read()
            if "compact_0" not in top:
                errors.append("decomposeParDict missing compact_0 region entry")
            if f"triso_{n_triso-1}" not in top:
                errors.append(f"decomposeParDict missing triso_{n_triso-1} region entry")

        for k in range(n_triso):
            # decompositionData
            dd = os.path.join(tmp, "constant", f"triso_{k}_decomp")
            if not os.path.exists(dd):
                errors.append(f"missing constant/triso_{k}_decomp")
                continue

            with open(dd) as f:
                body = f.read()

            paren = body.split("(")
            if len(paren) < 2:
                errors.append(f"triso_{k}_decomp: no parenthesis block found")
                continue
            nums = list(map(int, re.findall(r'\d+', paren[1].split(")")[0])))
            expected_rank = k % n_cores

            if len(nums) != n_cells_triso:
                errors.append(f"triso_{k}: {len(nums)} entries, expected {n_cells_triso}")
            elif any(r != expected_rank for r in nums):
                errors.append(f"triso_{k}: wrong rank (got {set(nums)}, expected {expected_rank})")

        if errors:
            print("FAILED:")
            for e in errors:
                print(f"  {e}")
        else:
            print(f"OK — {n_triso} TRISOs across {n_cores} cores, "
                  f"{n_cells_triso} cells each, rank assignment correct.")


if __name__ == "__main__":
    import sys
    if len(sys.argv) > 1 and sys.argv[1] == "test_parallel":
        n = int(sys.argv[2]) if len(sys.argv) > 2 else 10
        test_parallel_decomposition(n)
    else:
        build_case()
