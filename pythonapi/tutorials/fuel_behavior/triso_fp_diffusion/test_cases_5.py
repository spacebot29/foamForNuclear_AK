"""
Verification tests for IAEA HTGR FP diffusion benchmark case 5 (Cs + Ag).

A single simulation (case_5b) covers the full history:
  Phase 1 — 10 cycles × 100 efpd, T ramp 600→1000°C, Γ = 2×10²¹ n/cm²
  Phase 2 — 200 h heating at 1600°C (step change)

The case_5a snapshot (end-of-irradiation release) is read from case_5b at
T_IRRAD_END rather than from a separate simulation.

Reference values from Table 10.10.
Note: case_5a Cs has a 7-decade participant spread — no reliable reference;
that assertion is omitted.

Figure variants (Figs 10.6/10.7, FRESCO-II; values read off the log plots):
  - case_5b_1250: cycles up to 1250°C instead of 1000°C. This is what the
    thick FRESCO-II curves show. Ag must follow them in both phases, and Cs
    at the end of irradiation (T ≤ 1250°C).
  - FRESCO-II used D_SiC,Cs = 1.477e-16 m²/s at 1600°C (Eq. 10.9: 1.011e-16),
    so in the 1600°C heating our Cs with the spec D is ~3× below the thick
    Cesium curve (expected failure); case_5b_1250_fresco (Eq. 10.9 at Γ = 2,
    ×1.46, as doubleArrhenius) matches it.
  - The ×1.46 and Γ = 2 are applied at all temperatures and during the whole
    irradiation, but FRESCO-II's D is higher mainly near 1600°C:
    case_5b_1250_fresco Cs at the end of irradiation is too high (expected
    failure).
  - case_5b_fresco: no FRESCO-II curve exists; only checked that Ag is
    unchanged and Cs increases.
"""

import numpy as np
import pytest
from conftest import (run_case, read_fp_release, read_fp_release_at,
                      read_fp_history, assert_within_factor)
from cases_5._config import T_IRRAD_END


# ── case_5a snapshot (end of irradiation, read from case_5b output) ──────────
@pytest.mark.slow
def test_5a_ag_end_of_irradiation():
    run_case("case_5b")
    val = read_fp_release_at("case_5b", T_IRRAD_END)["Ag"]
    ref, tol_rel = 2e-5, 1.00
    rel_err = abs(val - ref) / ref
    assert rel_err < tol_rel, (
        f"case_5a (snapshot) Ag = {val:.6g}, expected ≈ {ref:.4g}  "
        f"(rel err = {rel_err * 100:+.1f} %, tol = {tol_rel * 100:.0f} %)"
    )


# ── case_5b final values (end of heating) ────────────────────────────────────
# fmt: off
@pytest.mark.parametrize("species,ref,tol_rel", [
    ("Cs", 6.5e-4, 0.80),
    ("Ag", 0.42,   0.50),
])
# fmt: on
@pytest.mark.slow
def test_5b_fp_release(species, ref, tol_rel):
    run_case("case_5b")
    final = read_fp_release("case_5b")[species]
    rel_err = abs(final - ref) / ref
    assert rel_err < tol_rel, (
        f"case_5b {species} = {final:.6g}, expected {ref:.4g}  "
        f"(rel err = {rel_err * 100:+.1f} %, tol = {tol_rel * 100:.0f} %)"
    )


# ── 1250°C cycles vs thick FRESCO-II curves (Figs 10.6/10.7) ─────────────────
_XFAIL_D = pytest.mark.xfail(
    strict=True, reason="FRESCO-II D_SiC,Cs at 1600°C is 1.46x the spec value")
_XFAIL_T = pytest.mark.xfail(
    strict=True, reason="x1.46 and Γ = 2 applied at all T; FRESCO-II D is higher mainly near 1600°C")

# fmt: off
@pytest.mark.parametrize("case_id,species,phase,ref,factor", [
    ("case_5b_1250",        "Ag", "irradiation", 0.07,   2.0),
    ("case_5b_1250",        "Cs", "irradiation", 1.2e-5, 2.0),
    ("case_5b_1250",        "Ag", "heating",     0.45,   1.3),
    pytest.param("case_5b_1250", "Cs", "heating", 3.5e-3, 1.5, marks=_XFAIL_D),
    ("case_5b_1250_fresco", "Ag", "heating",     0.45,   1.3),
    ("case_5b_1250_fresco", "Cs", "heating",     3.5e-3, 1.5),
    pytest.param("case_5b_1250_fresco", "Cs", "irradiation", 1.2e-5, 2.0, marks=_XFAIL_T),
])
# fmt: on
@pytest.mark.slow
def test_5_1250_vs_fresco_curves(case_id, species, phase, ref, factor):
    run_case(case_id)
    if phase == "irradiation":
        val = read_fp_release_at(case_id, T_IRRAD_END)[species]
    else:
        val = read_fp_release(case_id)[species]
    assert_within_factor(val, ref, factor, f"{case_id} {species} ({phase})")


@pytest.mark.slow
@pytest.mark.parametrize("case_id", ["case_5b", "case_5b_1250"])
def test_5_fresco_scales_cs_only(case_id):
    """Only the Cs coefficient is changed: the Ag history must not change."""
    for cid in (case_id, case_id + "_fresco"):
        run_case(cid)
    _, ref = read_fp_history(case_id)
    _, var = read_fp_history(case_id + "_fresco")
    np.testing.assert_allclose(var["Ag"], ref["Ag"], rtol=1e-6, atol=1e-30)
    assert var["Cs"][-1] > 2*ref["Cs"][-1]
