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
    Nucleate pool-boiling heat flux of water on a wall, Rohsenow correlation
    (n = 1), its derivative with respect to the wall temperature, and the
    saturated critical heat flux of Zuber with the constant of Lienhard and
    Dhir; saturation properties from IAPWS-IF97 at the liquid pressure.
    Header-only, standard C++ and OFFBEAT's IF97.H. Used by
    timeDependentLumpedFluidSink in liquid mode with boilingModel Rohsenow.

    CORRELATION (empirical)
    -----------------------
    Rohsenow's nucleate pool-boiling correlation [W. M. Rohsenow, "A method of
    correlating heat transfer data for surface boiling of liquids", Trans.
    ASME 74 (1952) 969-976], in the form of F. P. Incropera, D. P. DeWitt,
    T. L. Bergman, A. S. Lavine, "Fundamentals of Heat and Mass Transfer",
    6th ed., Wiley, 2007, Eq. (10.5):
        q''_NB = mu_l h_fg [g (rho_l - rho_v)/sigma]^(1/2)
                 [c_p,l (T_w - T_sat) / (C_sf h_fg Pr_l^n)]^3
    i.e. the boiling heat flux grows as the cube of the wall superheat
    T_w - T_sat; it is zero for T_w <= T_sat. n = 1 for water [Incropera,
    Sec. 10.4.1]; C_sf is the surface-fluid constant (user input, 0.013 by
    default as in OFFBEAT's coolantChannel, Rohsenow branch).
    Liquid properties at saturation, mu_l, c_p,l, k_l, rho_l, and rho_v,
    h_fg, sigma at T_sat(p), all from IAPWS-IF97 (OFFBEAT IF97.H):
        h_fg  = h_v(p) - h_l(p)           (exact difference of the IF97 enthalpies)
        Pr_l  = mu_l c_p,l / k_l
        sigma = IAPWS surface tension at T_sat (IF97::sigma97)
    Its derivative (used to linearise the boundary condition, see the BC):
        d q''_NB / d T_w = 3 q''_NB / (T_w - T_sat)

    CRITICAL HEAT FLUX (warning only)
    ---------------------------------
    Saturated pool boiling, Zuber's hydrodynamic limit with Lienhard & Dhir's
    constant [Incropera et al. 2007, Eq. (10.7), C = 0.149]:
        q''_max = 0.149 h_fg rho_v [sigma g (rho_l - rho_v) / rho_v^2]^(1/4)
    Subcooling raises the critical heat flux, so the saturated value is a
    conservative bound for the subcooled water of the capsule.

    g = 9.80665 m/s2 (3rd CGPM, 1901), same value as churchillChu.H.

SourceFiles
    rohsenow.H (header-only)

\mainauthor
    H. Fuentes - PSI (Paul Scherrer Institut, Switzerland)

\date
    October 2026

\*---------------------------------------------------------------------------*/

#ifndef rohsenow_H
#define rohsenow_H

#include "IF97.H"
#include <cmath>

namespace rohsenow
{

const double g = 9.80665;

// Saturation properties at pressure p [Pa], all SI
struct SatProperties
{
    double Tsat;     // K
    double mu_l;     // Pa s
    double cp_l;     // J/kg/K
    double k_l;      // W/m/K
    double Pr_l;     // -
    double rho_l;    // kg/m3
    double rho_v;    // kg/m3
    double h_fg;     // J/kg
    double sigma;    // N/m
};

inline SatProperties satProperties(const double p)
{
    SatProperties S;
    S.Tsat  = IF97::Tsat97(p);
    S.mu_l  = IF97::viscliq_p(p);
    S.cp_l  = IF97::cpliq_p(p);
    S.k_l   = IF97::tcondliq_p(p);
    S.Pr_l  = S.mu_l*S.cp_l/S.k_l;               // Pr = mu c_p / k
    S.rho_l = IF97::rholiq_p(p);
    S.rho_v = IF97::rhovap_p(p);
    S.h_fg  = IF97::hvap_p(p) - IF97::hliq_p(p);  // h_fg = h_v - h_l
    S.sigma = IF97::sigma97(S.Tsat);
    return S;
}

// Rohsenow: boiling heat flux [W/m2] at wall temperature Tw [K] (0 if Tw <= Tsat)
inline double qNB(const double Tw, const SatProperties& S, const double Csf)
{
    const double dT = Tw - S.Tsat;                // wall superheat
    if (dT <= 0) return 0.0;
    // q'' = mu_l h_fg [g (rho_l - rho_v)/sigma]^(1/2) [c_p,l dT/(C_sf h_fg Pr_l)]^3, n = 1
    const double X = S.cp_l*dT/(Csf*S.h_fg*S.Pr_l);
    return S.mu_l*S.h_fg*std::sqrt(g*(S.rho_l - S.rho_v)/S.sigma)*X*X*X;
}

// Zuber-Lienhard saturated critical heat flux [W/m2], C = 0.149
inline double qCHFsat(const SatProperties& S)
{
    return 0.149*S.h_fg*S.rho_v
          *std::pow(S.sigma*g*(S.rho_l - S.rho_v)/(S.rho_v*S.rho_v), 0.25);
}

} // End namespace rohsenow

#endif
