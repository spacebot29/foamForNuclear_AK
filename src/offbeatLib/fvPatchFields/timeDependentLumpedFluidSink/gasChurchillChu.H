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
    Free-convection heat-transfer coefficient between a vertical wall and the
    capsule gas (Ar-H2O mixture, properties from gasMixture.H), Churchill-Chu
    correlation (laminar or all-Ra form), and the curvature factor of a slender
    vertical cylinder (Cebeci 1974, as correlated by Popiel 2008).
    Header-only, standard C++ (no OpenFOAM code). Used by
    timeDependentLumpedFluidSink in gas mode with hConvRodFluidModel and/or
    hConvFluidWallModel churchillChu; the curvature factor is also applied to
    the cladding faces in liquid mode when the option curvature cebeci is set.
    The Nusselt formulas are the same as in churchillChu.H.

    CORRELATION (definitions, theory and correlation as in churchillChu.H)
    ----------------------------------------------------------------------
    [S. W. Churchill, H. H. S. Chu, Int. J. Heat Mass Transfer 18 (1975)
    1323-1329; F. P. Incropera, D. P. DeWitt, T. L. Bergman, A. S. Lavine,
    "Fundamentals of Heat and Mass Transfer", 6th ed., Wiley, 2007, Sec. 9.6]
        Ra  = g beta |T_w - T_f| L^3 / (nu alpha),  Gr = Ra / Pr
        psi = 1 + (0.492/Pr)^(9/16)
        laminar (Ra <= 1e9, Incropera Eq. 9.27): Nu = 0.68 + 0.670 Ra^(1/4) / psi^(4/9)
        all Ra  (Incropera Eq. 9.26):            Nu = {0.825 + 0.387 Ra^(1/6) / psi^(8/27)}^2
        h   = Nu k / L
    Properties at T_film = (T_w + T_f)/2 (film, default) or T_f (bulk), at the
    gas pressure p given by the caller (gasMixture.H).

    CURVATURE OF A SLENDER VERTICAL CYLINDER (option)
    -------------------------------------------------
    A vertical cylinder of diameter D behaves as a plate only if the boundary
    layer is thin compared with D, D/L >= 35/Gr_L^(1/4) [Incropera et al.
    2007, Sec. 9.6.3, after E. M. Sparrow, J. L. Gregg, Trans. ASME 78
    (1956) 1823-1828]. When it is not met, the plate value underestimates the
    Nusselt number. Average Nusselt number of an isothermal vertical cylinder from the
    numerical solutions of T. Cebeci (Proc. 5th Int. Heat Transfer Conf.,
    Tokyo, 1974, vol. 3, 15-19), as correlated by C. O. Popiel (Heat Transfer
    Eng. 29 (2008) 521-536):
        Nu_L / Nu_L,plate = 1 + 0.3 xi^0.909,   xi = 32^(1/2) Gr_L^(-1/4) L / D
    for 0.01 <= Pr <= 100 and 0 < xi < 5 (laminar boundary layer). The factor
    multiplies the Churchill-Chu value (laminar or all-Ra form, as chosen); the
    caller is told when xi > 5 (outside the range of the fit).

    g = 9.80665 m/s2 (3rd CGPM, 1901), as in churchillChu.H.

SourceFiles
    gasChurchillChu.H (header-only)

\mainauthor
    H. Fuentes - PSI (Paul Scherrer Institut, Switzerland)

\date
    October 2026

\*---------------------------------------------------------------------------*/

#ifndef gasChurchillChu_H
#define gasChurchillChu_H

#include "gasMixture.H"
#include <cmath>

namespace gasChurchillChu
{

const double g = 9.80665;            // m/s2

struct Result
{
    double h;        // W/m2/K
    double Nu;       // - (with the curvature factor)
    double Ra;       // -
    double fCurv;    // curvature factor (1 without)
    double xi;       // curvature parameter (0 without)
    gasMixture::Properties prop;
};

// Curvature factor of a vertical cylinder [Cebeci 1974; Popiel 2008]
inline double cebeciFactor(const double Gr, const double L, const double D, double& xi)
{
    if (!(Gr > 0)) { xi = 0; return 1.0; }               // no buoyancy: no correction
    xi = std::sqrt(32.0)*std::pow(Gr, -0.25)*L/D;
    return 1.0 + 0.3*std::pow(xi, 0.909);
}

// ---------------------------------------------------------------------------
//  h between a vertical wall at Tw and the gas at Tf [W/m2/K]; length L [m];
//  gas pressure p [Pa]; mole fraction x of H2O; D > 0: cylinder diameter
//  for the curvature factor, D <= 0: plate (no correction).
// ---------------------------------------------------------------------------
inline Result coefficient
(
    const double Tw, const double Tf, const double p, const double x,
    const double L, const bool laminar, const bool filmProperties,
    const double D
)
{
    Result R;
    R.prop = gasMixture::properties(filmProperties ? 0.5*(Tw + Tf) : Tf, p, x);
    const gasMixture::Properties& P = R.prop;

    // Ra = g beta |Tw - Tf| L^3 / (nu alpha)
    R.Ra = g*P.beta*std::fabs(Tw - Tf)*L*L*L/(P.nu*P.alpha);

    const double psi = 1.0 + std::pow(0.492/P.Pr, 9.0/16.0);
    double Nu;
    if (laminar)
    {
        Nu = 0.68 + 0.670*std::pow(R.Ra, 0.25)/std::pow(psi, 4.0/9.0);
    }
    else
    {
        const double s = 0.825 + 0.387*std::pow(R.Ra, 1.0/6.0)/std::pow(psi, 8.0/27.0);
        Nu = s*s;
    }

    R.fCurv = 1.0;
    R.xi    = 0.0;
    if (D > 0)
    {
        R.fCurv = cebeciFactor(R.Ra/P.Pr, L, D, R.xi);   // Gr = Ra / Pr
    }
    R.Nu = Nu*R.fCurv;
    R.h  = R.Nu*P.k/L;                                     // h = Nu k / L
    return R;
}

} // End namespace gasChurchillChu

#endif

// ************************************************************************* //
