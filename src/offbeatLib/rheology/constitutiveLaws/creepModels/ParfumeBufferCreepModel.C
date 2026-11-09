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

#include "ParfumeBufferCreepModel.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(ParfumeBufferCreepModel, 0);
    addToRunTimeSelectionTable
    (
        creepModel,
        ParfumeBufferCreepModel,
        dictionary
    );
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::ParfumeBufferCreepModel::ParfumeBufferCreepModel
(
    const fvMesh& mesh,
    const dictionary& lawDict
)
:
    linearIrradiationCreepModel(mesh, lawDict),
    creepAmp_
    (
        lawDict.lookupOrDefault<scalar>("creepAmplificationCoefficient", 2.0)
    )
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::ParfumeBufferCreepModel::~ParfumeBufferCreepModel()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

Foam::scalar Foam::ParfumeBufferCreepModel::creepCoefficient
(
    const scalar T,
    const scalar rho
) const
{
    // Correlation valid in 600-1350 C, held constant outside (PARFUME)
    const scalar Tc = max(min(T - 273.15, 1350.0), 600.0);

    // Density term 1 + 2.38 (1.9 - rho) with rho in g/cm3 and temperature
    // polynomial a0 - a1 Tc + a2 Tc^2 of PARFUME
    static const scalar densitySlope = 2.38;
    static const scalar refDensity = 1.9;
    static const scalar a0 = 2.193e-29;
    static const scalar a1 = 4.85e-32;
    static const scalar a2 = 4.0147e-35;

    // Ks in 1/(MPa n/m2), converted to 1/(Pa n/m2)
    return
        creepAmp_*(1 + densitySlope*(refDensity - rho/1e3))
       *(a0 - a1*Tc + a2*Tc*Tc)*1e-6;
}


// ************************************************************************* //
