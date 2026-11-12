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
    Free-convection heat-transfer coefficient between a vertical wall and
    liquid water, Churchill-Chu correlation (laminar or all-Ra form), with
    the water properties from IAPWS-IF97 at the liquid pressure, evaluated at
    the film or the bulk temperature. Header-only, standard C++ (no OpenFOAM
    code). Used by timeDependentLumpedFluidSink in liquid mode when
    hConvRodFluidModel and/or hConvFluidWallModel is churchillChu.

    WHAT IS A DEFINITION, WHAT IS THEORY, WHAT IS A CORRELATION
    -----------------------------------------------------------
    Definitions (exact by construction) [F. P. Incropera, D. P. DeWitt,
    T. L. Bergman, A. S. Lavine, "Fundamentals of Heat and Mass Transfer",
    6th ed., Wiley, 2007, Sec. 1.2, 6.4, 9.1-9.3]:
        h   : q'' = h (T_w - T_f)                 (defines h)
        Nu  = h L / k                             (Nusselt number)
        Gr  = g beta |T_w - T_f| L^3 / nu^2       (Grashof number)
        Pr  = nu / alpha                          (Prandtl number)
        Ra  = Gr Pr = g beta |T_w - T_f| L^3 / (nu alpha)   (Rayleigh number)
    so  h = Nu k / L  is exact once Nu is known.
    Theory: laminar boundary layer on an isothermal vertical plate (Boussinesq
    approximation, similarity solution) gives Nu proportional to Ra^(1/4)
    [S. Ostrach, NACA Report 1111, 1953; Incropera et al. 2007, Sec. 9.4].
    Correlation (fitted on measurements of many authors) [S. W. Churchill,
    H. H. S. Chu, Int. J. Heat Mass Transfer 18 (1975) 1323-1329]; the Pr
    function joins the low- and high-Pr asymptotes [S. W. Churchill, R. Usagi,
    AIChE J. 18 (1972) 1121-1128]:
        laminar, Ra <= 1e9 (Incropera Eq. 9.27):
            Nu = 0.68 + 0.670 Ra^(1/4) / [1 + (0.492/Pr)^(9/16)]^(4/9)
        all Ra (Incropera Eq. 9.26):
            Nu = { 0.825 + 0.387 Ra^(1/6) / [1 + (0.492/Pr)^(9/16)]^(8/27) }^2
    The same correlation holds for a wall colder than the fluid (the boundary
    layer then flows downwards) [Incropera et al. 2007, Sec. 9.6], hence |dT|.

    PROPERTIES OF THE WATER
    -----------------------
    k, mu, rho, c_p from IAPWS-IF97 as implemented in OFFBEAT (IF97.H, SI
    units), at the liquid pressure p and at a reference temperature chosen by
    the caller:
      - film (default): T_film = (T_w + T_f)/2, the convention of the
        correlation [Incropera et al. 2007, Sec. 9.6];
      - bulk          : T_f, the water temperature (option, used to compare
        with system-code results that evaluate the properties of the fluid
        volume).
    In this file the reference temperature is called Tfilm in both cases.
        nu    = mu / rho                 kinematic viscosity [m2/s]
        alpha = k / (rho c_p)            thermal diffusivity [m2/s]
        Pr    = nu / alpha = mu c_p / k
        beta  = -(1/rho) (d rho / d T)_p, central difference over +-0.5 K on
                the IF97 density (not the coolantChannel table, which is valid
                only from 278 to 373 K at 1 atm).
    The correlation is for single-phase LIQUID: T_film is limited to the IF97
    Region-1 range and kept 0.5 K + dTbeta below Tsat(p), so that IF97 never
    switches to the vapour region; the caller is told when this happens
    (filmClamped). Below about 4 degC the density of water decreases with
    temperature (beta < 0); beta is then set to 0 (no buoyancy, Nu at its
    Ra = 0 value) and the caller is told (betaClipped).

    g = 9.80665 m/s2, standard acceleration of gravity (conventional value,
    3rd CGPM, 1901).

SourceFiles
    churchillChu.H (header-only)

\mainauthor
    H. Fuentes - PSI (Paul Scherrer Institut, Switzerland)

\date
    October 2026

\*---------------------------------------------------------------------------*/

#ifndef churchillChu_H
#define churchillChu_H

#include "IF97.H"
#include <cmath>
#include <algorithm>

namespace churchillChu
{

// Water properties at the film temperature (all SI)
struct Properties
{
    double Tfilm;        // K, film temperature actually used (after limits)
    double k;            // W/m/K
    double nu;           // m2/s
    double alpha;        // m2/s
    double beta;         // 1/K
    double Pr;           // -
    bool   filmClamped;  // true if Tfilm was limited (range or saturation)
    bool   betaClipped;  // true if beta < 0 was set to 0
};

// Result of one evaluation
struct Result
{
    double h;            // W/m2/K
    double Nu;           // -
    double Ra;           // -
    Properties prop;
};

// Standard acceleration of gravity [m/s2] (3rd CGPM, 1901)
const double g = 9.80665;

// Half-width of the central difference used for beta [K]
const double dTbeta = 0.5;

// ---------------------------------------------------------------------------
//  Liquid properties at (Tfilm, p). Tsat is the saturation temperature at p
//  (passed by the caller, IF97 Eq. 31).
// ---------------------------------------------------------------------------
inline Properties liquidProperties(double Tfilm, const double p, const double Tsat)
{
    Properties P;
    P.filmClamped = false;
    P.betaClipped = false;

    // IF97 Region 1: 273.15 K <= T <= 623.15 K [IAPWS R7-97(2012), Sec. 4],
    // and below Tsat(p) for a liquid. The central difference for beta needs
    // T +- dTbeta inside the same range.
    const double Tlo = 273.15 + dTbeta;
    const double Thi = std::min(623.15, Tsat - 0.5) - dTbeta;
    if (Tfilm < Tlo) { Tfilm = Tlo; P.filmClamped = true; }
    if (Tfilm > Thi) { Tfilm = Thi; P.filmClamped = true; }
    P.Tfilm = Tfilm;

    const double rho = IF97::rhomass_Tp(Tfilm, p);     // kg/m3
    const double cp  = IF97::cpmass_Tp(Tfilm, p);      // J/kg/K
    const double mu  = IF97::visc_Tp(Tfilm, p);        // Pa s
    P.k              = IF97::tcond_Tp(Tfilm, p);       // W/m/K

    P.nu    = mu/rho;                 // nu = mu / rho
    P.alpha = P.k/(rho*cp);           // alpha = k / (rho c_p)
    P.Pr    = mu*cp/P.k;              // Pr = nu / alpha = mu c_p / k

    // beta = -(1/rho) d rho / d T at constant p, central difference
    const double rhoP = IF97::rhomass_Tp(Tfilm + dTbeta, p);
    const double rhoM = IF97::rhomass_Tp(Tfilm - dTbeta, p);
    P.beta = -(rhoP - rhoM)/(2.0*dTbeta*rho);
    if (P.beta < 0) { P.beta = 0; P.betaClipped = true; }

    return P;
}

// ---------------------------------------------------------------------------
//  Heat-transfer coefficient between a vertical wall at Tw and water at Tf
//  [W/m2/K], length L [m], pressure p [Pa], Tsat(p) [K].
//  laminar = true : Incropera Eq. 9.27 (valid for Ra <= 1e9)
//  laminar = false: Incropera Eq. 9.26 (all Ra)
//  filmProperties = true : properties at (Tw + Tf)/2 (default), false: at Tf
// ---------------------------------------------------------------------------
inline Result coefficient
(
    const double Tw, const double Tf, const double p, const double Tsat,
    const double L, const bool laminar, const bool filmProperties = true
)
{
    Result R;
    // reference temperature of the properties: film (Tw + Tf)/2 or bulk Tf
    R.prop = liquidProperties(filmProperties ? 0.5*(Tw + Tf) : Tf, p, Tsat);
    const Properties& P = R.prop;

    // Ra = g beta |Tw - Tf| L^3 / (nu alpha)
    R.Ra = g*P.beta*std::fabs(Tw - Tf)*L*L*L/(P.nu*P.alpha);

    // psi = [1 + (0.492/Pr)^(9/16)], the Prandtl-number factor
    const double psi = 1.0 + std::pow(0.492/P.Pr, 9.0/16.0);
    if (laminar)
    {
        // Nu = 0.68 + 0.670 Ra^(1/4) / psi^(4/9)
        R.Nu = 0.68 + 0.670*std::pow(R.Ra, 0.25)/std::pow(psi, 4.0/9.0);
    }
    else
    {
        // Nu = { 0.825 + 0.387 Ra^(1/6) / psi^(8/27) }^2
        const double s = 0.825 + 0.387*std::pow(R.Ra, 1.0/6.0)/std::pow(psi, 8.0/27.0);
        R.Nu = s*s;
    }

    // h = Nu k / L (definition of Nu)
    R.h = R.Nu*P.k/L;
    return R;
}

} // End namespace churchillChu

#endif

// ************************************************************************* //
