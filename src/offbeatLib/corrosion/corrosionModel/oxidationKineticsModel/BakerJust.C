/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2025 OpenFOAM Foundation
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

\*---------------------------------------------------------------------------*/

#include "BakerJust.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameAndDebug(BakerJust, 0);

addToRunTimeSelectionTable
(
    oxidationKineticsModel,
    BakerJust,
    dictionary
);


BakerJust::BakerJust
(
    const dictionary& dict
)
:
    oxidationKineticsModel(dict)
{}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void BakerJust::correctOxideThickness
(
    scalar& S,
    const scalar S0,
    const scalar Ti,
    const scalar Tb,
    const scalar q,
    const scalar phi,
    const scalar dt
) const
{
    const scalar As = 1.883e-4;
    const scalar QsR = 22898.8;

    S = sqrt( As*exp(-QsR/Ti)*dt + pow(S0, 2.0) );
}

} // End namespace Foam

// ************************************************************************* //
