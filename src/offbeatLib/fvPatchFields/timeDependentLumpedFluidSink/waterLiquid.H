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
    Properties of liquid water for the liquid node of the
    timeDependentLumpedFluidSink boundary condition: density (to fix the mass
    of water at start-up), isobaric specific heat (heat capacity of the node,
    C = m c_p) and saturation temperature. Thin wrapper around OFFBEAT's
    IAPWS-IF97 implementation (materials/iapws/IF97.H); it contains no
    OpenFOAM code, only standard C++.

    THE PHYSICAL MODEL
    ------------------
    The liquid is a closed system (constant mass m, sealed capsule) with a free
    surface, so its pressure p is imposed from outside and its volume follows
    the thermal expansion. For a closed system the first law reads
        delta Q = dU + p dV = dH - V dp
    and with h(T, p) one has  dh = c_p dT + v (1 - T alpha_p) dp, hence
        delta Q = m c_p dT - T V alpha_p dp
    [H. B. Callen, "Thermodynamics and an Introduction to Thermostatistics",
     2nd ed., Wiley, 1985, Sec. 3.9; c_p = (dh/dT) at constant p].
    At constant pressure (dp = 0) the heat capacity of the liquid node is thus
        C = m * c_p(T, p)   [J/K].

    WATER PROPERTIES
    ----------------
    All water properties come from the IAPWS Industrial Formulation 1997
    (IAPWS-IF97), as implemented in OFFBEAT by  materials/iapws/IF97.H
    (CoolProp-IF97 v2.1.3, I. H. Bell, 2015). Reference document:
       IAPWS, "Revised Release on the IAPWS Industrial Formulation 1997 for
       the Thermodynamic Properties of Water and Steam", IAPWS R7-97(2012).
    and the original paper:
       W. Wagner et al., J. Eng. Gas Turbines Power 122 (2000) 150-182.

    The IF97 functions used here, with the equation they implement:
       IF97::rhomass_Tp(T,p)  density, Region 1 (liquid), from the specific
                              volume v = (dg/dp)_T of the Gibbs free energy
                              g(p,T), IF97 Eq. (7) and Table 3:  rho = 1/v
       IF97::cpmass_Tp(T,p)   isobaric specific heat, IF97 Table 3:
                              c_p = -R tau^2 g_tautau
                              (g = dimensionless Gibbs energy, tau = 1386 K/T,
                               subscripts = partial derivatives)
       IF97::Tsat97(p)        saturation temperature, IF97 Eq. (31) (Region 4)

    Validity limits of IF97 Region 1 (liquid): 273.15 K <= T <= 623.15 K and
    psat(T) <= p <= 100 MPa  [IAPWS R7-97(2012), Sec. 4]. The caller limits
    the temperature to this range; outside it the IF97 functions would throw a
    C++ exception or switch to the vapour region.

SourceFiles
    waterLiquid.H (header-only)

\mainauthor
    H. Fuentes - PSI (Paul Scherrer Institut, Switzerland)

\date
    October 2026

\*---------------------------------------------------------------------------*/

#ifndef waterLiquid_H
#define waterLiquid_H

#include "IF97.H"     // OFFBEAT's IAPWS-IF97 implementation (path set in Make/options)
#include <algorithm>  // std::max

namespace waterLiquid
{

// ---------------------------------------------------------------------------
//  Density of the liquid at (T, p)  [kg/m3]
// ---------------------------------------------------------------------------
// Used ONCE, at start-up, to fix the mass of water:  m = rho(T0, p0) * V.
// The caller must check beforehand that (T, p) is liquid, i.e. T < Tsat(p).
inline double density(const double T, const double p)
{
    return IF97::rhomass_Tp(T, p);   // IF97 Region 1, rho = 1/v, Eq. (7)
}


// ---------------------------------------------------------------------------
//  Isobaric specific heat of the liquid at (T, p)  [J/kg/K]
// ---------------------------------------------------------------------------
// IF97 Table 3 (Region 1):  c_p = -R tau^2 g_tautau.
// Heat capacity of the liquid node at constant pressure: C = m * c_p.
inline double liquidCp(const double T, const double p)
{
    return IF97::cpmass_Tp(T, p);
}


// ---------------------------------------------------------------------------
//  Saturation temperature at pressure p  [K]
// ---------------------------------------------------------------------------
// IF97 Eq. (31), the saturation-temperature equation (Region 4).
// It is defined only for  611.213 Pa <= p <= 22.064 MPa (critical pressure).
// Above the critical pressure there is no liquid/vapour transition at all,
// so no boiling can occur: we return the critical temperature 647.096 K and
// set  supercritical = true  so that the caller knows it.
inline double saturationTemperature(const double p, bool& supercritical)
{
    if (p >= IF97::Pcrit)
    {
        supercritical = true;
        return IF97::Tcrit;
    }
    supercritical = false;
    return IF97::Tsat97(std::max(p, IF97::Pmin));
}

} // End namespace waterLiquid

#endif
// ************************************************************************* //
