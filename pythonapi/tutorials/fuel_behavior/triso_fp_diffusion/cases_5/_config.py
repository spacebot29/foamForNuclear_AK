"""
IAEA HTGR FP diffusion benchmark — case 5 (full TRISO, Cs + Ag, cyclic irradiation).

Irradiation conditions (Table 10.5):
  10 cycles × 100 efpd, temperature ramp 600→1000°C per cycle,
  10 % FIMA, fast fluence Γ = 2×10²⁵ n/m² = 2×10²¹ n/cm².

Case 5a: results reported immediately after irradiation (t = 24 000 h).
Case 5b: irradiation + 200 h post-irradiation heating at 1600°C.

Reference values from Table 10.10.

Case 5b_1250: same as 5b with a 1250°C cycle maximum. It is not a benchmark
case; it is the FRESCO-II rerun shown with thick lines in Figs 10.6/10.7.
"""

import math

# ── Kernel material parameters (must match materials.UO2 in case.py) ──────
_RHO_TD         = 10960.0   # kg/m³  theoretical density
_DENSITY_FRAC   = 10810.0/10960.0   # 10.81 g/cm3 (TECDOC Table 10.2)
_M_UO2          = 0.270     # kg/mol
_N_A            = 6.022e23  # /mol
_E_FISSION      = 3.2e-11   # J per fission

# ── Cyclic irradiation phase ──────────────────────────────────────────────
N_CYCLES        = 10
EFPD_PER_CYCLE  = 100
CYCLE_DURATION  = EFPD_PER_CYCLE * 86400    # 8 640 000 s  (100 efpd)
T_IRRAD_END     = N_CYCLES * CYCLE_DURATION  # 86 400 000 s (24 000 h)

T_IRRAD_LOW     = 873.15     # 600°C  — start of each irradiation cycle
T_IRRAD_HIGH    = 1273.15    # 1000°C — end of each irradiation cycle
T_IRRAD_HIGH_1250 = 1523.15  # 1250°C — FRESCO-II variant (Figs 10.6/10.7)
T_HEATING       = 1873.15    # 1600°C — post-irradiation heating (case_5b only)

# Number density of U atoms (= UO2 molecule density)
_N_f = _RHO_TD * _DENSITY_FRAC * _N_A / _M_UO2   # /m³

# VHGR [W/m³] for 10% FIMA in T_IRRAD_END seconds
VHGR = 0.10 * _N_f * _E_FISSION / T_IRRAD_END

# Fast flux rate [n/cm²/s] to accumulate Γ = 2×10²¹ n/cm² in T_IRRAD_END s
# OFFBEAT fastFlux is E > 0.18 MeV; the benchmark Γ is E > 0.1 MeV (Γ = 1.1·Γ_0.18)
FAST_FLUX_RATE = 2.0e21 / 1.1 / T_IRRAD_END   # n/cm²/s, E > 0.18 MeV

MAT = {
    "Buffer": dict(
        density=1000, conductivity=4.0, heatCapacity=720, emissivity=1.0,
        YoungModulus=3.96e10, PoissonRatio=0.33, thermalExpansion=5.5e-6, Tref=1608,
    ),
    "IPyC|OPyC": dict(
        density=1900, conductivity=4.0, heatCapacity=720, emissivity=1.0,
        YoungModulus=3.96e10, PoissonRatio=0.33, thermalExpansion=5.5e-6, Tref=1608,
    ),
    "SiC": dict(
        density=3200, conductivity=13.9, heatCapacity=620, emissivity=0.0,
        YoungModulus=3.7e11, PoissonRatio=0.13, thermalExpansion=4.9e-6, Tref=1608,
    ),
}

_FULL_TRISO = [
    ("Kernel", 250.0, 50),
    ("Buffer", 350.0, 30),
    ("IPyC",   390.0, 15),
    ("SiC",    425.0, 15),
    ("OPyC",   465.0, 15),
]

CASES = {
    # ── Single simulation covering full history: irradiation + heating ─────────
    # Case 5a (irradiation-end snapshot) and case 5b (post-heating) are both
    # extracted from this one run in post-processing.
    # deltaT = 1 h = 3 600 s  →  24 000 steps irradiation + 200 steps heating.
    "case_5b": {
        "layers":    _FULL_TRISO,
        "mat_names": ["Kernel", "Buffer", "IPyC|OPyC", "SiC"],
        "t_heating": T_IRRAD_END,                # heating phase starts here
        "endTime":   T_IRRAD_END + 200 * 3600,   # 87 120 000 s (24 200 h)
        "deltaT":    3600,                        # 1 h per step throughout
        # Table 10.10:
        #   5a (at T_IRRAD_END): Ag ~2×10⁻⁵ (Cs reference unreliable)
        #   5b (at end of heating): Cs ~6.5×10⁻⁴, Ag ~0.42
        "expected_5a": {"Ag": 2e-5},
        "expected":    {"Cs": 6.5e-4, "Ag": 0.42},
    },
    # Not a benchmark case: 1250°C cycle maximum (thick curves in Figs 10.6/10.7)
    "case_5b_1250": {
        "layers":    _FULL_TRISO,
        "mat_names": ["Kernel", "Buffer", "IPyC|OPyC", "SiC"],
        "t_heating": T_IRRAD_END,
        "endTime":   T_IRRAD_END + 200 * 3600,
        "deltaT":    3600,
        "T_high":    T_IRRAD_HIGH_1250,
    },
}

# ── SiC Cs diffusion variants (not benchmark cases; see test_cases_*.py) ─────
# TECDOC-1674 §10: Eq. 10.9 gives D_SiC,Cs(1600°C, Γ=2) = 1.011e-16 m²/s, but the
# FRESCO-II results (reference curves in the figures) used D = 1.477e-16 m²/s.
# "sic_cs" replaces the built-in SiC Cs correlation by a doubleArrhenius with
# Eq. 10.9 at Γ = 2 (fluence fixed, also during irradiation), optionally scaled.
_FRESCO = 1.477e-16/1.011e-16


def _sic_cs(scale=1.0):
    """Eq. 10.9 at Γ = 2 (10²⁵ n/m², E > 0.1 MeV), times scale."""
    return dict(d1=5.5e-14*math.exp(2/5)*scale, q1=125e3, d2=1.6e-2*scale, q2=514e3)


for _cid in ("case_5b", "case_5b_1250"):
    CASES[_cid + "_fresco"] = {k: v for k, v in CASES[_cid].items()
                               if not k.startswith("expected")}
    CASES[_cid + "_fresco"]["sic_cs"] = _sic_cs(_FRESCO)
