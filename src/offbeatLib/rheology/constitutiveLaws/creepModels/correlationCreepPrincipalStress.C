/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2013 OpenFOAM Foundation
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

#include "correlationCreepPrincipalStress.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(correlationCreepPrincipalStress, 0);
    addToRunTimeSelectionTable
    (
        creepModel,
        correlationCreepPrincipalStress,
        dictionary
    );
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::correlationCreepPrincipalStress::correlationCreepPrincipalStress
(
    const fvMesh& mesh,
    const dictionary& lawDict
)
:
    linearIrradiationCreepModel(mesh, lawDict),
    A_(lawDict.get<scalarField>("coefficientList"))
{
    if (A_.size() != 3)
    {
        FatalIOErrorInFunction(lawDict)
            << "coefficientList needs 3 entries (a0 a1 a2 of"
            << " a0 + a1 T + a2 T^2, T in C), got " << A_.size()
            << exit(FatalIOError);
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::correlationCreepPrincipalStress::~correlationCreepPrincipalStress()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

Foam::scalar Foam::correlationCreepPrincipalStress::creepCoefficient
(
    const scalar T,
    const scalar rho
) const
{
    const scalar Tc = T - 273.15;

    return (A_[0] + A_[1]*Tc + A_[2]*Tc*Tc)*1e-6/1e25;
}


// ************************************************************************* //
