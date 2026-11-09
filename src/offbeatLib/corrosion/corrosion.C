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

#include "corrosion.H"
#include "zeroGradientFvPatchField.H"
#include "addToRunTimeSelectionTable.H"
#include "mechanicsSubSolver.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(corrosion, 0);
    defineRunTimeSelectionTable(corrosion, dictionary);
    addToRunTimeSelectionTable
    (
        corrosion, 
        corrosion, 
        dictionary
    );
}

// * * * * * * * * * * * * * Static Member Functions * * * * * * * * * * * * //


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //


// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::corrosion::corrosion
(
    fvMesh& mesh,
    const materials& mat,
    const dictionary& corrosionDict
)
:
    mesh_(mesh),
    mat_(mat),
    corrosionDict_(corrosionDict),
    oxideThickness_
    (
        IOobject
        (
            "oxideThickness",
            mesh.time().timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedScalar("oxideThickness", dimLength, 0.0)
    ),
    DMetalThickness_
    (
        IOobject
        (
            "DMetalThickness",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh_,
        dimensionedScalar("DMetalThickness", dimLength, 0.0)
    ),
    updateMesh_(corrosionDict_.lookupOrDefault<bool>("updateMesh", false))
{
    // Create the old-time field now, so that it is stored at the start of
    // the first time step and not after its first outer iteration
    oxideThickness_.oldTime();
}

// * * * * * * * * * * * * * * * * Selectors * * * * * * * * * * * * * * * * //

Foam::autoPtr<Foam::corrosion>
Foam::corrosion::New
(
    fvMesh& mesh,
    const materials& mat,
    const dictionary& solverDict
)
{
    // Default pick type
    word type("none");

    // Prepare options dict
    dictionary corrosionOptDict
    (
        solverDict.subOrEmptyDict("corrosionOptions")
    );

    if (solverDict.found("corrosion"))
    {
        if (solverDict.isDict("corrosion"))
        {
            // Case 1: corrosion is a dictionary
            corrosionOptDict = solverDict.subDict("corrosion");
            corrosionOptDict.lookup("type") >> type;
        }
        else
        {
            // Case 2: corrosion is a word (type)
            solverDict.lookup("corrosion") >> type;
            // corrosionOptDict stays as corrosionOptions
        }
    }
    
    // Map deprecated `fromLatestTime` and `constant` into new name `none`
    if (type == "fromLatestTime" || type == "constant")
    {
        WarningIn("corrosion::New(fvMesh&, const materials&, const dictionary&)")
            << "Type '" << type << "' for `corrosion` is deprecated. "
            << "Please use 'none' instead." << endl;

        type = "none";
    }

    Info << "Selecting corrosion: " << type << endl;
    auto cstrIter
        = dictionaryConstructorTablePtr_->find(type);

    if (cstrIter == dictionaryConstructorTablePtr_->end())
    {
        FatalErrorIn("corrosion::New(const fvMesh& mesh, volScalarField& Q)")
            << "Unknown corrosion type "
            << type << nl << nl
            << "Valid types are:" << endl
            << dictionaryConstructorTablePtr_->toc()
            << exit(FatalError);
    }

    if (debug)
    {
        Info<< "Selecting corrosion type "
            << type << endl;
    }
    
    autoPtr<corrosion> corrosionPtr
    (
        cstrIter()(mesh, mat, corrosionOptDict)
    );

    // Without a corrosion model an oxide read from file has no effect
    const scalar maxS = max(mag(corrosionPtr->oxideThickness())).value();

    if (type == typeName && maxS > 0)
    {
        WarningIn("corrosion::New(fvMesh&, const materials&, const dictionary&)")
            << "oxideThickness holds an oxide (max " << maxS << " m), but "
            << "corrosion 'none' applies no oxide thermal resistance. For a "
            << "fixed oxide use 'byPatch' with ZircaloyOuterCorrosion and "
            << "oxidationKinetics { type none; }." << endl;
    }

    return corrosionPtr;
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::corrosion::~corrosion()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::corrosion::updateMesh()
{
    if(updateMesh_)
    {
        // Calculate surface displacement proportional to oxide increment
        surfaceVectorField nf(mesh_.Sf()/mesh_.magSf());
        surfaceVectorField DDf = -DMetalThickness_*nf;

        tmp<volVectorField> tmetalThicknessDD
        (
            new volVectorField
            (
                IOobject
                (
                    "tmetalThicknessDD",
                    mesh_.time().timeName(),
                    mesh_,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                mesh_,
                dimensionedVector("0", dimLength, vector::zero)
            )
        );

        volVectorField& metalThicknessDD(tmetalThicknessDD.ref());

        forAll(metalThicknessDD.boundaryField(), patchID)
        {
            labelList faceCells(mesh_.boundary()[patchID].faceCells());

            // Set the boundary displacement
            metalThicknessDD.boundaryFieldRef()[patchID] = 
            DDf.boundaryField()[patchID];

            // Set the inner field displacement
            forAll(faceCells, cellI)
            {
                metalThicknessDD[faceCells[cellI]] += DDf.boundaryField()[patchID][cellI];
            }
        }

        metalThicknessDD.correctBoundaryConditions();

        // Call mechanicsSubSolver static function
        mechanicsSubSolver::updateMesh(mesh_, metalThicknessDD);
    }      
}
// ************************************************************************* //
