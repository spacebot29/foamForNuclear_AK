"""
Input data for the CRP-6 in-pile cases 9-13 (IAEA TECDOC-1674 §9.3,
Tables 9.12-9.14), mean particle. No foamForNuclear dependency.

Imposed by the benchmark (§9.3.2): constant dFIMA/dt, active kernel heat
production, swelling, densification, fission gas release and CO production
(Proksch); buffer disconnected from kernel and IPyC with close-to-zero
stiffness and no irradiation-induced dimensional change; one uniform
time- and volume-averaged temperature. PyC and SiC elastic constants as in
cases 3-8 (Table 9.6).
"""

NA = 6.02214076e23
DAY = 86400.0

# Table 9.6 (cases 3-8, also used for 9-13)
PYC_E, PYC_NU = 3.96e10, 0.33
SIC_E, SIC_NU = 3.7e11, 0.13

# Table 9.8: PyC swelling strain-rate correlations, 1/(1e25 n/m2), x in 1e25 n/m2
SWELLING = {
    # (e): piecewise, constant rate above x = 6.08
    "e": dict(
        radialCoefficients=[-1.43234e-1, 2.62692e-1, -1.74247e-1,
                            5.67549e-2, -8.36313e-3, 4.52013e-4],
        tangentialCoefficients=[-3.24737e-2, 9.07826e-3, -2.10029e-3, 1.30457e-4],
        transitionFluence=6.08,
        radialCoefficientsHigh=[0.0954],
        tangentialCoefficientsHigh=[-0.0249],
    ),
    "f": dict(
        radialCoefficients=[-2.13483e-2, 1.64999e-2, -3.80252e-3, 4.73765e-4],
        tangentialCoefficients=[-1.83549e-2, -3.29740e-3, 5.47396e-3, -1.03249e-3],
    ),
}

# Table 9.14: PyC creep (MPa 1e25 n/m2)^-1 and creep Poisson ratio, swelling,
# Weibull mean strength (MPa) and modulus of PyC and SiC
_PROPS_STRESS3 = dict(
    creep=4.93e-4, creepNu=0.4, swelling="e",
    pycStrength=200.0, pycModulus=5.0, sicStrength=873.0, sicModulus=8.02,
)
_PROPS_NPR = dict(
    creep=2.70e-4, creepNu=0.5, swelling="f",
    pycStrength=218.0, pycModulus=9.5, sicStrength=572.0, sicModulus=6.0,
)

# Tables 9.12 and 9.13 (mean values): kernel diameter and layer thicknesses (um),
# densities (kg/m3), U-235 enrichment (wt fraction), O/U, C/U, irradiation time
# (efpd), EOL burnup (% FIMA), EOL fast fluence (1e25 n/m2, E > 0.18 MeV),
# irradiation temperature (K)
CASES = {
    "case_9": dict(  # HRB-22
        kernelDiameter=544.0, Buffer=97.0, IPyC=33.0, SiC=34.0, OPyC=39.0,
        rhoKernel=10840.0, rhoBuffer=1100.0, rhoIPyC=1850.0, rhoOPyC=1850.0,
        enrichment=0.0407, OU=2.0, CU=0.0,
        efpd=89.0, FIMA=4.79, fluence=2.1, T=1303.0 + 273.15,
        **_PROPS_STRESS3,
    ),
    "case_10": dict(  # HFR-K3/B/2
        kernelDiameter=497.0, Buffer=94.0, IPyC=41.0, SiC=36.0, OPyC=40.0,
        rhoKernel=10810.0, rhoBuffer=1000.0, rhoIPyC=1880.0, rhoOPyC=1880.0,
        enrichment=0.0982, OU=2.0, CU=0.0,
        efpd=359.0, FIMA=10.0, fluence=5.3, T=1073.0 + 273.15,
        **_PROPS_STRESS3,
    ),
    "case_11": dict(  # HFR-P4/3
        kernelDiameter=497.0, Buffer=94.0, IPyC=41.0, SiC=36.0, OPyC=40.0,
        rhoKernel=10810.0, rhoBuffer=1000.0, rhoIPyC=1880.0, rhoOPyC=1880.0,
        enrichment=0.0982, OU=2.0, CU=0.0,
        efpd=351.0, FIMA=14.0, fluence=7.2, T=1335.0 + 273.15,
        **_PROPS_STRESS3,
    ),
    "case_12": dict(  # NPR-1 A5, UCO kernel (UO2 property correlations, no CO)
        kernelDiameter=200.0, Buffer=102.0, IPyC=53.0, SiC=35.0, OPyC=39.0,
        rhoKernel=10520.0, rhoBuffer=960.0, rhoIPyC=1920.0, rhoOPyC=1860.0,
        enrichment=0.9315, OU=1.51, CU=0.36,
        efpd=170.0, FIMA=79.0, fluence=3.8, T=1260.0 + 273.15,
        **_PROPS_NPR,
    ),
    "case_13": dict(  # HFR-EU1 (Table 9.13; temperature given in K)
        kernelDiameter=502.0, Buffer=95.0, IPyC=41.0, SiC=35.0, OPyC=40.0,
        rhoKernel=10810.0, rhoBuffer=1010.0, rhoIPyC=1870.0, rhoOPyC=1870.0,
        enrichment=0.167, OU=2.0, CU=0.0,
        efpd=600.0, FIMA=20.0, fluence=5.4, T=1298.0,
        **_PROPS_STRESS3,
    ),
}

ENERGY_PER_FISSION = 3.2e-11  # J, OFFBEAT globalOptions default
P_AMBIENT = 0.1e6             # Pa
UO2_TD = 10960.0              # kg/m3


def heavy_metal_density(cfg):
    """U atoms per m3 of kernel (mean U molar mass from the enrichment)."""
    w5 = cfg["enrichment"]
    MU = 1.0/(w5/235.0439 + (1.0 - w5)/238.0508)
    M = MU + cfg["OU"]*15.999 + cfg["CU"]*12.011
    return cfg["rhoKernel"]/(M*1e-3)*NA


def power_density(cfg):
    """Kernel power (W/m3) giving the EOL burnup at constant fission rate."""
    t = cfg["efpd"]*DAY
    return cfg["FIMA"]/100.0*heavy_metal_density(cfg)/t*ENERGY_PER_FISSION


def fast_flux(cfg):
    """Fast flux (n/cm2/s, E > 0.18 MeV) giving the EOL fluence."""
    return cfg["fluence"]*1e25/1e4/(cfg["efpd"]*DAY)
