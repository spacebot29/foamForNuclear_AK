"""
Verification tests for IAEA HTGR FP diffusion benchmark cases 4a–4d.

Cases 4 mirror cases 3 but add pre-irradiation fast fluence
Γ = 2×10²¹ n/cm² (E > 0.1 MeV, Table 10.5), which enhances D_Cs(SiC) via
exp(Γ/5) with Γ in 10²⁵ n/m². The input is Γ/1.1 because OFFBEAT's fastFlux is
E > 0.18 MeV; the SiC model converts back.

Cases 4a–4c track Cs-137 and Ag-110m.
Case 4d: SiC cracks at 1600°C (t=0), IPyC+OPyC crack at 1800°C (t_switch)
→ tracks Cs-137 and Kr-85 (same failure sequence and species as case 3e).

Reference values from Table 10.9.

case_4a_fresco: 4a with the D_SiC,Cs used by FRESCO-II (1.477e-16 m²/s at
1600°C instead of 1.011e-16, TECDOC-1674 §10). Its Cs must match the FRESCO-II
"Cesium case 4a" curve of Fig. 10.7 (≈ 1.5e-3, also the top of the Table 10.9
spread, 1.47e-3); case_4a with the spec D does not (≈6× low, expected failure).
Only the Cs coefficient changes, so Ag must be identical in both runs.
"""

import numpy as np
import pytest
from conftest import run_case, read_fp_release, read_fp_history, assert_within_factor

# fmt: off
@pytest.mark.parametrize("case_id,species,ref,tol_rel,tol_abs", [
    # Wide Cs tolerance: Table 10.9 shows 4a spread of 1.64e-4 – 1.47e-3
    ("case_4a", "Cs", 4.10e-4, 1.00, None),
    ("case_4a", "Ag", 0.43,    0.30, None),
    ("case_4b", "Cs", 0.21,    0.10, None),
    ("case_4b", "Ag", 0.89,    0.10, None),
    pytest.param("case_4c", "Cs", 0.23, 0.10, None,  marks=pytest.mark.slow),
    pytest.param("case_4c", "Ag", 0.93, 0.10, None,  marks=pytest.mark.slow),
    # case_4d: Kr-85 (not Ag), same failure sequence as case_3e
    pytest.param("case_4d", "Cs", 1.0,  None, 0.05,  marks=pytest.mark.slow),
    pytest.param("case_4d", "Kr", 1.0,  None, 0.05,  marks=pytest.mark.slow),
])
# fmt: on
def test_fp_release(case_id, species, ref, tol_rel, tol_abs):
    run_case(case_id)
    final = read_fp_release(case_id)[species]

    if tol_abs is not None:
        assert abs(final - ref) <= tol_abs, (
            f"{case_id} {species} = {final:.6g}, expected ≈ {ref:.4g}  "
            f"(abs err = {abs(final - ref):.4g}, tol = {tol_abs})"
        )
    else:
        rel_err = abs(final - ref) / ref
        assert rel_err < tol_rel, (
            f"{case_id} {species} = {final:.6g}, expected {ref:.4g}  "
            f"(rel err = {rel_err * 100:+.1f} %, tol = {tol_rel * 100:.0f} %)"
        )


# ── D_SiC,Cs used by FRESCO-II ───────────────────────────────────────────────
# fmt: off
@pytest.mark.parametrize("case_id", [
    "case_4a_fresco",
    pytest.param("case_4a", marks=pytest.mark.xfail(
        strict=True, reason="spec D_SiC is 1.46x lower than FRESCO-II's: ~6x lower release")),
])
# fmt: on
def test_4a_cs_vs_fresco(case_id):
    run_case(case_id)
    assert_within_factor(read_fp_release(case_id)["Cs"], 1.5e-3, 1.3, f"{case_id} Cs")


def test_4a_fresco_scales_cs_only():
    """Only the Cs coefficient is changed: the Ag history must not change."""
    for cid in ("case_4a", "case_4a_fresco"):
        run_case(cid)
    _, ref = read_fp_history("case_4a")
    _, var = read_fp_history("case_4a_fresco")
    np.testing.assert_allclose(var["Ag"], ref["Ag"], rtol=1e-6, atol=1e-30)
    assert var["Cs"][-1] > 2*ref["Cs"][-1]
