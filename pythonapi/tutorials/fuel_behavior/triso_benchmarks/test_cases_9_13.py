"""
Verification tests for the CRP-6 in-pile cases 9-13 (mean particle).

Asserts that the end-of-life gas pressure and SiC tangential stress at the
inner SiC surface fall within the range of the CRP-6 participants
(TECDOC-1674 Figs 9.17-9.21), and that the Weibull failure probability
matches Pf = 1 - exp(-ln2 (sigma_t,max/sigma_50)^m).

Each case runs in 10-35 s; marked @pytest.mark.slow.
Deselect with:  pytest -m "not slow"
"""

import glob
import math
import os
import re

import numpy as np
import pytest
from conftest import read_last_sigma, run_case, MPa

um = 1e-6
TOL = 0.5   # MPa

# End-of-life range of the participants' curves that reach end of life [MPa]
PRESSURE = {
    "case_9":  (0.72, 16.0),
    "case_10": (0.25, 19.2),
    "case_11": (6.2, 74.5),
    "case_12": (2.4, 29.5),
    "case_13": (12.2, 84.2),
}
SIC_STRESS = {
    "case_9":  (-167.0, -75.8),
    "case_10": (-184.2, -92.5),
    "case_11": (-215.5, 437.8),
    "case_12": (-183.1, 147.8),
    "case_13": (-126.8, 433.0),
}

# Inner SiC radius [um] and SiC Weibull median strength [MPa], modulus
R_SIC = {"case_9": 402.0, "case_10": 383.5, "case_11": 383.5,
         "case_12": 255.0, "case_13": 387.0}
WEIBULL = {"case_12": (572.0, 6.0)}
WEIBULL_DEFAULT = (873.0, 8.02)

CASES = list(PRESSURE)


def last_pressure(case_dir):
    log = open(os.path.join(case_dir, "log.offbeat")).read()
    return float(re.findall(r"Gas pressure: (\S+)", log)[-1]) / MPa


def read_weibull(case_dir):
    f = glob.glob(os.path.join(
        case_dir, "postProcessing", "weibullFailure", "*", "weibullFailure.dat"))[0]
    with open(f) as fh:
        header = fh.readline().lstrip("#").split()
    data = np.loadtxt(f, comments="#", ndmin=2)
    return {k: data[:, i] for i, k in enumerate(header)}


@pytest.mark.slow
@pytest.mark.parametrize("case_id", CASES)
def test_gas_pressure(case_id):
    case_dir = run_case("cases_9_13", case_id)
    p = last_pressure(case_dir)
    lo, hi = PRESSURE[case_id]
    assert lo - TOL <= p <= hi + TOL, (
        f"{case_id} gas pressure = {p:.2f} MPa, CRP-6 range = [{lo}, {hi}] MPa")


@pytest.mark.slow
@pytest.mark.parametrize("case_id", CASES)
def test_sic_tangential_stress(case_id):
    case_dir = run_case("cases_9_13", case_id)
    r, _, st = read_last_sigma(case_dir)
    # First sample inside the SiC
    val = st[np.argmax(r > R_SIC[case_id] * um)] / MPa
    lo, hi = SIC_STRESS[case_id]
    assert lo - TOL <= val <= hi + TOL, (
        f"{case_id} SiC σ_θ = {val:.1f} MPa, CRP-6 range = [{lo}, {hi}] MPa")


@pytest.mark.slow
@pytest.mark.parametrize("case_id", CASES)
def test_weibull(case_id):
    case_dir = run_case("cases_9_13", case_id)
    w = read_weibull(case_dir)
    s50, m = WEIBULL.get(case_id, WEIBULL_DEFAULT)
    pf = -np.expm1(-math.log(2) * (w["sigmaMax_SiC"] / (s50 * MPa))**m)
    err = np.max(np.abs(pf - w["Pf_SiC"]) / np.maximum(pf, 1e-30))
    assert err < 1e-5, f"{case_id} Weibull relative error {err:.2g}"
