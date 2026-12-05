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

\*---------------------------------------------------------------------------*/

#include "yieldStressUO2Scanair.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(yieldStressUO2Scanair, 0);
    addToRunTimeSelectionTable
    (
        yieldStressModel,
        yieldStressUO2Scanair,
        dictionary
    );
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::scalar Foam::yieldStressUO2Scanair::sigmaY(const scalar T) const
{
    // Lamare and Latche (1995) law with T in Celsius, result in Pa
    const scalar sigmaLow = (133.4 + (T - 273.15)/460.0)*1e6;

    const scalar Tramp = softeningTemperature_ - transitionWidth_;

    if (T <= Tramp)
    {
        return sigmaLow;
    }
    else if (T >= softeningTemperature_)
    {
        return residualYieldStress_;
    }

    const scalar f = (T - Tramp)/max(transitionWidth_, SMALL);

    return (1 - f)*sigmaLow + f*residualYieldStress_;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::yieldStressUO2Scanair::yieldStressUO2Scanair
(
    const fvMesh& mesh,
    const dictionary& lawDict
)
:
    yieldStressModel(mesh, lawDict),
    softeningTemperature_
    (
        lawDict.lookupOrDefault<scalar>("softeningTemperature", 2003.15)
    ),
    residualYieldStress_
    (
        lawDict.lookupOrDefault<scalar>("residualYieldStress", 1e6)
    ),
    transitionWidth_
    (
        lawDict.lookupOrDefault<scalar>("transitionWidth", 20.0)
    )
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::yieldStressUO2Scanair::~yieldStressUO2Scanair()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::yieldStressUO2Scanair::correctYieldStress
(
    const labelList& addr
)
{
    const volScalarField& T = mesh_.lookupObject<volScalarField>("T");

    forAll(addr, i)
    {
        const label cellI = addr[i];

        sigmaY_[cellI] = sigmaY(T[cellI]);
        Hp_[cellI] = 0;

        // Boundary faces of the cell
        const cell& c = mesh_.cells()[cellI];

        forAll(c, faceI)
        {
            const label patchID = mesh_.boundaryMesh().whichPatch(c[faceI]);

            if (patchID > -1 && sigmaY_.boundaryField()[patchID].size())
            {
                const label faceID =
                    mesh_.boundaryMesh()[patchID].whichFace(c[faceI]);

                sigmaY_.boundaryFieldRef()[patchID][faceID] =
                    sigmaY(T.boundaryField()[patchID][faceID]);

                Hp_.boundaryFieldRef()[patchID][faceID] = 0;
            }
        }
    }
}


// ************************************************************************* //
