/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           |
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
    along with OpenFOAM. If not, see <http://www.gnu.org/licenses/>.

InNamespace
    Foam

Description
    Film temperature 0.5 (T1 + T2) for the IF97 (T, p) property calls of the
    coolant channel. A value exactly on the saturation line (saturated bulk
    and a wall without heat flux, e.g. along the plenum) has no phase in
    IF97 (T, p) and throws: it is moved 1e-6 K to the liquid side.

SourceFiles
    filmTemperature.H

\*---------------------------------------------------------------------------*/

#ifndef filmTemperature_H
#define filmTemperature_H

#include "scalar.H"
#include "IF97.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

inline scalar filmTemperature(const scalar T1, const scalar T2, const scalar p)
{
    const scalar Tfilm = 0.5*(T1 + T2);
    const scalar Tsat = IF97::Tsat97(p);

    return (mag(Tfilm - Tsat) < 1e-6) ? Tsat - 1e-6 : Tfilm;
}

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
