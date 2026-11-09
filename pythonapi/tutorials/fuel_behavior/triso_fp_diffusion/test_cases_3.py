"""
Verification tests for IAEA HTGR FP diffusion benchmark cases 3a–3e.

Cases 3a/3b (Table 10.8) — full TRISO, single-phase heating, 200 h:
  3a (1600°C): participant spread 6.59×10⁻⁵ – 1.15×10⁻³ → 50 % relative.
  3b (1800°C): cluster 0.203–0.218 → 10 % relative.

Cases 3c–3e — two-phase heating, 400 h total:
  3c: cluster 0.220–0.239 → 10 % relative.
  3d/3e: Cs → 1 once coatings fail → ±0.05 absolute.

SiC Cs diffusion coefficient variants of 3a (see cases_3/_config.py):
  The case 3 spec has no fluence (Γ = 0): D_SiC,Cs(1600°C) = 9.23e-17 m²/s.
  TECDOC-1674 §10 quotes Eq. 10.9 at Γ = 2 (1.011e-16) and states that FRESCO-II
  used 1.477e-16. 3a is in the release-front regime (L²/D ≈ 3700 h ≫ 200 h),
  so release grows much faster than D (×1.1 in D → ×1.7 in release).
  - case_3a_G2:     D of Eq. 10.9  → Fig. 10.3 dotted "analytical'" ≈ 1.3e-4
  - case_3a_fresco: D of FRESCO-II → Fig. 10.3 Germany (FRESCO-II) ≈ 1.1e-3
  - case_3a (spec D) does NOT match FRESCO-II (≈12× low): expected failure.
"""

import pytest
from conftest import run_case, read_fp_release, assert_within_factor

EXPECTED_CS = {
    "case_3a": 1.54447e-4,
    "case_3b": 0.210283,
    "case_3c": 0.225066,
    "case_3d": 1.0,
    "case_3e": 1.0,
}


@pytest.mark.parametrize("case_id,tol_rel,tol_abs", [
    ("case_3a", 0.50,  None  ),
    ("case_3b", 0.10,  None  ),
    pytest.param("case_3c", 0.10, None,  marks=pytest.mark.slow),
    pytest.param("case_3d", None, 0.05,  marks=pytest.mark.slow),
    pytest.param("case_3e", None, 0.05,  marks=pytest.mark.slow),
])
def test_cs_release(case_id, tol_rel, tol_abs):
    run_case(case_id)
    final = read_fp_release(case_id)["Cs"]
    ref = EXPECTED_CS[case_id]

    if tol_abs is not None:
        assert abs(final - ref) <= tol_abs, (
            f"{case_id} Cs = {final:.6g}, expected ≈ {ref:.4g}  "
            f"(abs err = {abs(final-ref):.4g}, tol = {tol_abs})"
        )
    else:
        rel_err = abs(final - ref) / ref
        assert rel_err < tol_rel, (
            f"{case_id} Cs = {final:.6g}, expected {ref:.4g}  "
            f"(rel err = {rel_err*100:+.1f} %, tol = {tol_rel*100:.0f} %)"
        )


# ── SiC Cs diffusion coefficient variants of case 3a ─────────────────────────
# References read off the log plot of Fig. 10.3 → factor tolerance.
# fmt: off
@pytest.mark.parametrize("case_id,ref,factor", [
    ("case_3a_G2",     1.3e-4,  1.5),   # dotted "analytical'" (Eq. 10.9 D)
    ("case_3a_fresco", 1.1e-3,  1.3),   # Germany / FRESCO-II (D = 1.477e-16)
    pytest.param("case_3a", 1.1e-3, 1.3, marks=pytest.mark.xfail(
        strict=True, reason="spec D_SiC is 1.6x lower than FRESCO-II's: ~12x lower release")),
])
# fmt: on
def test_3a_sic_diffusion_variants(case_id, ref, factor):
    run_case(case_id)
    assert_within_factor(read_fp_release(case_id)["Cs"], ref, factor, f"{case_id} Cs")


def test_3a_release_increases_with_sic_diffusion():
    """D_SiC: case_3a < case_3a_G2 < case_3a_fresco → release in the same order."""
    vals = []
    for cid in ("case_3a", "case_3a_G2", "case_3a_fresco"):
        run_case(cid)
        vals.append(read_fp_release(cid)["Cs"])
    assert vals[0] < vals[1] < vals[2], f"Cs release not increasing with D_SiC: {vals}"
