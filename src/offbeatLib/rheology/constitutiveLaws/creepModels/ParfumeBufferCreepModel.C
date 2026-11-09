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
    C_amp(lawDict.lookupOrDefault<scalar>("creepAmplificationCoefficient", 2.0)),
    par1(2.38),
    par2(1.9),
    par3(2.193e-29),
    par4(4.85e-32),
    par5(4.0147e-35)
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
    //- Correlation valid in 600-1350 C, held constant outside (PARFUME)
    const scalar Tc = max(min(T - 273.15, 1350.0), 600.0);

    //- Ks in 1/(MPa n/m2), converted to 1/(Pa n/m2)
    return C_amp*(1 + par1*(par2 - rho/1e3))*(par3 - par4*Tc + par5*Tc*Tc)*1e-6;
}


// ************************************************************************* //
