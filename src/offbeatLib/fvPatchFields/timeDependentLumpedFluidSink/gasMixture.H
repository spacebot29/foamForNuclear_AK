/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright held by original author
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Description
    Properties of the capsule gas, an ideal mixture of argon and water vapour
    of mole fraction x_H2O, as needed by a free-convection correlation:
    thermal conductivity, dynamic viscosity, density, specific heat and
    expansion coefficient. Dilute-gas transport properties of the pure gases,
    Wilke (viscosity) and Mason-Saxena (conductivity) mixing rules, ideal-gas
    density, c_p and beta. Header-only, standard C++ (no OpenFOAM code). Used
    by timeDependentLumpedFluidSink in gas mode through gasChurchillChu.H.

    DILUTE-GAS (LOW-DENSITY) TRANSPORT PROPERTIES OF THE PURE GASES
    ---------------------------------------------------------------
    The capsule gas is at a few bar and several hundred kelvin: the transport
    properties are those of the dilute gas, functions of T only. The density
    correction is below 0.5 % for argon and below 1 % for steam above 500 K at
    0.35 MPa; it reaches 5 % on the conductivity of steam near its saturation
    temperature (CoolProp, full formulations vs dilute limit). It is
    neglected.

    Argon [E. W. Lemmon, R. T. Jacobsen, "Viscosity and thermal conductivity
    equations for nitrogen, oxygen, argon, and air", Int. J. Thermophys. 25
    (2004) 21-69, Eqs. (2)-(5), Tables I-IV, argon]:
        mu0 [uPa s]   = 0.0266958 sqrt(M T) / (sigma^2 Omega(T*))
                        M = 39.948 g/mol, sigma = 0.335 nm, T* = T/(eps/k),
                        eps/k = 143.2 K
        Omega(T*)     = exp( sum_{i=0..4} b_i (ln T*)^i ),
                        b = 0.431, -0.4623, 0.08406, 0.005341, -0.00331
        lambda0 [mW/m/K] = N1 mu0[uPa s] + N2 tau^t2,  tau = Tc/T,
                        Tc = 150.687 K, N1 = 0.8158, N2 = -0.432, t2 = -0.77
    Water vapour, dilute-gas terms of the IAPWS formulations:
        mu0 [uPa s]   = 100 sqrt(Tb) / sum_{i=0..3} H_i / Tb^i,   Tb = T/647.096 K,
                        H = 1.67752, 2.20462, 0.6366564, -0.241605
                        [IAPWS R12-08, "Release on the IAPWS formulation 2008 for
                        the viscosity of ordinary water substance", Eq. (11),
                        Table 1; M. L. Huber et al., J. Phys. Chem. Ref. Data 38
                        (2009) 101-125]
        lambda0 [mW/m/K] = sqrt(Tb) / sum_{k=0..4} L_k / Tb^k,
                        L = 2.443221e-3, 1.323095e-2, 6.770357e-3,
                            -3.454586e-3, 4.096266e-4
                        [IAPWS R15-11, "Release on the IAPWS formulation 2011 for
                        the thermal conductivity of ordinary water substance",
                        Eq. (16), Table 1; M. L. Huber et al., J. Phys. Chem.
                        Ref. Data 41 (2012) 033102]

    MIXTURE
    -------
    Viscosity, rule of Wilke [C. R. Wilke, J. Chem. Phys. 18 (1950) 517-519;
    R. B. Bird, W. E. Stewart, E. N. Lightfoot, "Transport Phenomena", 2nd ed.,
    Wiley, 2002, Eqs. (1.4-15), (1.4-16)]:
        mu_mix  = sum_a x_a mu_a / sum_b x_b Phi_ab
        Phi_ab  = [1 + (mu_a/mu_b)^(1/2) (M_b/M_a)^(1/4)]^2 / [8 (1 + M_a/M_b)]^(1/2)
    Thermal conductivity, same form with the same Phi_ab (Wassiljewa equation
    with the Mason-Saxena approximation) [Bird et al. 2002, Eq. (9.3-17);
    E. A. Mason, S. C. Saxena, Phys. Fluids 1 (1958) 361-369]:
        k_mix   = sum_a x_a k_a / sum_b x_b Phi_ab
    Molar mass, specific heat, density (ideal gas mixture) [Cengel & Boles,
    chapter "Gas mixtures", as in deriveConstants() and cvGas()]:
        M_mix   = x_H2O M_H2O + (1 - x_H2O) M_Ar
        c_p,mol = x_H2O c_p,H2O(T) + (1 - x_H2O) 5/2 R_u
                  c_p,H2O: NIST-JANAF table, the same 16 points and the same
                  clamped linear interpolation as cvGas() [M. W. Chase Jr.,
                  J. Phys. Chem. Ref. Data, Monograph 9 (1998)];
                  argon monatomic, c_p = 5/2 R_u [Callen 1985, Sec. 3.4]
        c_p     = c_p,mol / M_mix                       [J/kg/K]
        rho     = p M_mix / (R_u T)                     [kg/m3]
        beta    = 1/T  (ideal gas, beta = -(1/rho)(d rho/d T)_p)
                  [Incropera et al. 2007, Eq. (9.10) and the text below it]
    R_u = 8.314462618 J/mol/K (CODATA 2018, exact); M_Ar = 39.948 g/mol,
    M_H2O = 18.01528 g/mol (CIAAW), the values of deriveConstants().

    RANGE
    -----
    The property temperature is limited to [273.15 K, 2000 K] (the caller is
    told when this happens, filmClamped): the IAPWS dilute-gas terms are
    established from the triple point to above 1173 K, the argon equations
    from 83.8 to 2000 K (Lemmon & Jacobsen 2004).

SourceFiles
    gasMixture.H (header-only)

\mainauthor
    H. Fuentes - PSI (Paul Scherrer Institut, Switzerland)

\date
    October 2026

\*---------------------------------------------------------------------------*/

#ifndef gasMixture_H
#define gasMixture_H

#include <cmath>
#include <algorithm>

namespace gasMixture
{

const double Ru   = 8.314462618;     // J/mol/K (CODATA 2018, exact)
const double MAr  = 0.039948;        // kg/mol (CIAAW), as deriveConstants()
const double MH2O = 0.01801528;      // kg/mol (CIAAW), as deriveConstants()
const double Tlow  = 273.15;         // K, lower limit of the property temperature
const double Thigh = 2000.0;         // K, upper limit

// ---------------------------------------------------------------------------
//  Argon, dilute gas [Lemmon & Jacobsen 2004]
// ---------------------------------------------------------------------------
inline double muAr(const double T)                        // Pa s
{
    static const double b[5] = {0.431, -0.4623, 0.08406, 0.005341, -0.00331};
    const double lnTs = std::log(T/143.2);                 // ln T*, T* = T/(eps/k)
    double s = 0, lp = 1;
    for (int i = 0; i < 5; ++i) { s += b[i]*lp; lp *= lnTs; }
    const double Omega = std::exp(s);                      // collision integral
    // mu0 = 0.0266958 sqrt(M T)/(sigma^2 Omega)  [uPa s], M in g/mol, sigma in nm
    return 0.0266958*std::sqrt(39.948*T)/(0.335*0.335*Omega)*1e-6;
}

inline double kAr(const double T)                         // W/m/K
{
    const double tau = 150.687/T;                          // Tc/T
    // lambda0 = N1 mu0[uPa s] + N2 tau^t2  [mW/m/K]
    return (0.8158*muAr(T)*1e6 - 0.432*std::pow(tau, -0.77))*1e-3;
}

// ---------------------------------------------------------------------------
//  Water vapour, dilute gas [IAPWS R12-08 Eq. (11); IAPWS R15-11 Eq. (16)]
// ---------------------------------------------------------------------------
inline double muH2O(const double T)                       // Pa s
{
    static const double H[4] = {1.67752, 2.20462, 0.6366564, -0.241605};
    const double Tb = T/647.096;
    double s = 0, tp = 1;
    for (int i = 0; i < 4; ++i) { s += H[i]/tp; tp *= Tb; }
    return 100.0*std::sqrt(Tb)/s*1e-6;                     // uPa s -> Pa s
}

inline double kH2O(const double T)                        // W/m/K
{
    static const double L[5] =
        {2.443221e-3, 1.323095e-2, 6.770357e-3, -3.454586e-3, 4.096266e-4};
    const double Tb = T/647.096;
    double s = 0, tp = 1;
    for (int k = 0; k < 5; ++k) { s += L[k]/tp; tp *= Tb; }
    return std::sqrt(Tb)/s*1e-3;                           // mW/m/K -> W/m/K
}

// ---------------------------------------------------------------------------
//  Molar c_p of water vapour [J/mol/K]: the NIST-JANAF table of cvGas()
// ---------------------------------------------------------------------------
inline double cpMolH2O(const double T)
{
    static const double Tt[16] =
        {300,400,500,600,700,800,900,1000,1100,1200,1300,1400,1500,1600,1800,2000};
    static const double cp[16] =
        {33.60,34.26,35.23,36.33,37.50,38.71,39.91,41.12,42.28,
         43.37,44.38,45.31,46.16,46.93,48.28,49.39};
    if (T <= Tt[0])  return cp[0];
    if (T >= Tt[15]) return cp[15];
    int i = 0;
    while (i < 15 && T > Tt[i+1]) i++;
    const double f = (T - Tt[i])/(Tt[i+1] - Tt[i]);
    return cp[i] + f*(cp[i+1] - cp[i]);
}

// Wilke interaction coefficient Phi_ab [Bird et al. 2002, Eq. (1.4-16)]
inline double phi(const double mua, const double mub, const double Ma, const double Mb)
{
    const double num = 1.0 + std::sqrt(mua/mub)*std::pow(Mb/Ma, 0.25);
    return num*num/std::sqrt(8.0*(1.0 + Ma/Mb));
}

struct Properties
{
    double T;            // K, temperature actually used (after limits)
    double k;            // W/m/K
    double mu;           // Pa s
    double rho;          // kg/m3
    double cp;           // J/kg/K
    double nu;           // m2/s
    double alpha;        // m2/s
    double beta;         // 1/K
    double Pr;           // -
    bool   clamped;      // true if T was limited
};

// ---------------------------------------------------------------------------
//  Properties of the Ar-H2O mixture at (T, p), mole fraction x of H2O
// ---------------------------------------------------------------------------
inline Properties properties(double T, const double p, const double x)
{
    Properties P;
    P.clamped = false;
    if (T < Tlow)  { T = Tlow;  P.clamped = true; }
    if (T > Thigh) { T = Thigh; P.clamped = true; }
    P.T = T;

    const double ya = 1.0 - x, yw = x;                     // mole fractions Ar, H2O
    const double ma = muAr(T),  mw = muH2O(T);
    const double ka = kAr(T),   kw = kH2O(T);

    // Wilke / Mason-Saxena: denominators sum_b x_b Phi_ab (Phi_aa = 1)
    const double Da = ya + yw*phi(ma, mw, MAr, MH2O);
    const double Dw = yw + ya*phi(mw, ma, MH2O, MAr);
    P.mu = (ya > 0 ? ya*ma/Da : 0.0) + (yw > 0 ? yw*mw/Dw : 0.0);
    P.k  = (ya > 0 ? ya*ka/Da : 0.0) + (yw > 0 ? yw*kw/Dw : 0.0);

    const double Mmix = yw*MH2O + ya*MAr;                  // kg/mol
    const double cpm  = yw*cpMolH2O(T) + ya*2.5*Ru;        // J/mol/K
    P.cp    = cpm/Mmix;                                    // J/kg/K
    P.rho   = p*Mmix/(Ru*T);                               // ideal gas
    P.beta  = 1.0/T;                                       // ideal gas
    P.nu    = P.mu/P.rho;                                  // nu = mu / rho
    P.alpha = P.k/(P.rho*P.cp);                            // alpha = k / (rho c_p)
    P.Pr    = P.mu*P.cp/P.k;                               // Pr = nu / alpha
    return P;
}

} // End namespace gasMixture

#endif

// ************************************************************************* //
