/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2020 OpenFOAM Foundation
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

#include "multiMaterialInterface.H"


// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(multiMaterialInterface, 0);
    defineRunTimeSelectionTable(multiMaterialInterface, dictionary);
}

// * * * * * * * * * * * * * Static Member Functions * * * * * * * * * * * * //


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //


// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::multiMaterialInterface::multiMaterialInterface
(
    const fvMesh& mesh,
    const dictionary& dict
)
:
    mesh_(mesh),
    weightsEps_
    (
        IOobject
        (
            "multiMaterialWeightsEps",
            mesh_.time().timeName(),
            mesh_
        ),
        mesh_,
        dimensionedScalar(word(), dimless, 0.0)
    ),
    weightsGrad_
    (
        IOobject
        (
            "multiMaterialWeightsGrad",
            mesh_.time().timeName(),
            mesh_
        ),
        mesh_,
        dimensionedScalar(word(), dimless, 0.0)
    ),
    zonesChecked_(false)
{}


// * * * * * * * * * * * * * * * * Selectors * * * * * * * * * * * * * * * * //

Foam::autoPtr<Foam::multiMaterialInterface>
Foam::multiMaterialInterface::New
(
    const fvMesh& mesh,
    const dictionary& dict
)
{
    word typeName(dict.lookup("type"));
    Info<< "Selecting multi-material interface type " << typeName << endl;

    auto cstrIter =
        dictionaryConstructorTablePtr_->find(typeName);

    if (cstrIter == dictionaryConstructorTablePtr_->end())
    {
        FatalErrorInFunction
            << "Unknown multi-material interface type " << typeName 
            << endl << endl
            << "Valid multi-material interface types are : " << endl
            << dictionaryConstructorTablePtr_->sortedToc()
            << exit(FatalError);
    }

    return autoPtr<multiMaterialInterface>(cstrIter()(mesh, dict));
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::multiMaterialInterface::~multiMaterialInterface()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::multiMaterialInterface::update()
{
    correct();

    if (zonesChecked_)
    {
        return;
    }
    zonesChecked_ = true;

    // Faces between two different cellZones with a partial correction
    labelList zoneIDs(mesh_.nCells(), -1);

    forAll(mesh_.cellZones(), zoneI)
    {
        UIndirectList<label>(zoneIDs, mesh_.cellZones()[zoneI]) = zoneI;
    }

    const labelList& owner = mesh_.owner();
    const labelList& neighbour = mesh_.neighbour();
    const scalarField& wGrad = weightsGrad_.primitiveField();

    label nPartial = 0;

    forAll(neighbour, faceI)
    {
        if (zoneIDs[owner[faceI]] != zoneIDs[neighbour[faceI]] && wGrad[faceI] < 1)
        {
            nPartial++;
        }
    }

    reduce(nPartial, sumOp<label>());

    if (nPartial)
    {
        WarningInFunction
            << nPartial << " faces between two different cellZones have a "
            << "gradient weight below 1. Bonded material interfaces need "
            << "weight 1 (e.g. interfaceWeights 1 for type cellZone): below 1 "
            << "the modulus 2mu+lambda is averaged linearly and the traction "
            << "continuity is lost." << endl;
    }
}



// ************************************************************************* //
