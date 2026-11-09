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
#include "mechanicsSubSolver.H"
#include "mapPolyMesh.H"
#include "polyTopoChange.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(corrosion, 0);
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::dictionary Foam::corrosion::patchDicts(const dictionary& solverDict)
{
    // Deprecated: corrosion <type>; with the options in corrosionOptions
    word oldType;
    dictionary oldDict(solverDict.subOrEmptyDict("corrosionOptions"));

    if (solverDict.isDict("corrosion"))
    {
        const dictionary& corrosionDict = solverDict.subDict("corrosion");

        // A patch dictionary per entry, unless the deprecated
        // corrosion { type <type>; ... } is given
        if (!corrosionDict.found("type") || corrosionDict.isDict("type"))
        {
            return corrosionDict;
        }

        oldType = corrosionDict.get<word>("type");
        oldDict = corrosionDict;
    }
    else if (solverDict.found("corrosion"))
    {
        oldType = solverDict.get<word>("corrosion");
    }
    else
    {
        return dictionary();
    }

    if (oldType == "none")
    {
        return dictionary();
    }

    if (oldType == "byPatch")
    {
        WarningInFunction
            << "corrosion type byPatch is deprecated: give the patch "
            << "dictionaries directly in corrosion, e.g." << nl
            << "    corrosion { <patch> { type oxideLayer; kinetics "
            << "EpriKwuCe; } }" << nl << endl;

        return oldDict.subDict("patches");
    }

    if (oldType == "fromLatestTime" || oldType == "constant")
    {
        WarningInFunction
            << "corrosion " << oldType << " is deprecated: without a "
            << "corrosion dictionary the oxide does not evolve." << nl << endl;

        return dictionary();
    }

    FatalIOErrorInFunction(solverDict)
        << "Unknown corrosion " << oldType << ". Give the patch dictionaries "
        << "in corrosion, e.g." << nl
        << "    corrosion { <patch> { type oxideLayer; kinetics EpriKwuCe; } }"
        << exit(FatalIOError);

    return dictionary();
}


void Foam::corrosion::updateMesh()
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
    models_(),
    patchIDs_(),
    polyTopoChanger_(),
    currentTimeIndex_(-1)
{
    // Create the old-time field now, so that it is stored at the start of
    // the first time step and not after its first outer iteration
    oxideThickness_.oldTime();

    const wordList names(corrosionDict.sortedToc());

    models_.setSize(names.size());
    patchIDs_.setSize(names.size());

    forAll(names, i)
    {
        const word& name = names[i];
        const label patchID(mesh_.boundary().findPatchID(name));

        if (patchID == -1 || !corrosionDict.isDict(name))
        {
            FatalIOErrorInFunction(corrosionDict)
                << "Entry \"" << name << "\" of the corrosion dictionary is "
                << "not a patch dictionary." << nl
                << "Valid patches: " << mesh_.boundaryMesh().names()
                << exit(FatalIOError);
        }

        patchIDs_[i] = patchID;

        const dictionary& patchDict = corrosionDict.subDict(name);

        word type;

        if (patchDict.found("corrosionModel"))
        {
            type = patchDict.get<word>("corrosionModel");

            WarningInFunction
                << "Keyword 'corrosionModel' is deprecated. "
                << "Please use the keyword 'type' instead." << nl << endl;
        }
        else
        {
            type = patchDict.get<word>("type");
        }

        if (type == "ZircaloyOuterCorrosion")
        {
            WarningInFunction
                << "Corrosion model ZircaloyOuterCorrosion is now called "
                << "oxideLayer." << nl << endl;

            type = "oxideLayer";
        }

        Info<< "Corrosion on patch " << name << ":" << endl;

        models_.set(i, corrosionModel::New(type, mesh_, patchDict, patchID));
    }

    if (models_.size())
    {
        polyTopoChanger_.reset(new layerAdditionRemovalPolyTopoChanger(mesh));
    }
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
    autoPtr<corrosion> corrosionPtr
    (
        new corrosion(mesh, mat, patchDicts(solverDict))
    );

    // Without a corrosion model an oxide read from file has no effect
    const scalar maxS = max(mag(corrosionPtr->oxideThickness())).value();

    if (corrosionPtr->models_.empty() && maxS > 0)
    {
        WarningInFunction
            << "oxideThickness holds an oxide (max " << maxS << " m), but "
            << "no corrosion model applies its thermal resistance. For a "
            << "fixed oxide use" << nl
            << "    corrosion { <patch> { type oxideLayer; kinetics none; } }"
            << nl << endl;
    }

    return corrosionPtr;
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::corrosion::~corrosion()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::corrosion::correct()
{
    if (models_.empty())
    {
        return;
    }

    // Decide whether to update the mesh based on the patch-specific models
    bool updateMesh(false);

    // Store oxide thickness for relaxing
    oxideThickness_.storePrevIter();

    // Correct models and decide whether to update the mesh or not
    forAll(models_, i)
    {
        const label patchID(patchIDs_[i]);

        models_[i].correct(oxideThickness_, patchID);

        const scalarField& S = oxideThickness_.boundaryField()[patchID];
        const scalarField& magSf = mesh_.boundary()[patchID].magSf();

        Info<< "Corrosion summary on patch "
            << mesh_.boundaryMesh()[patchID].name() << ":" << nl
            << tab << "Average oxide layer thickness: " << gSum(S*magSf)/gSum(magSf)
            << nl << endl;

        if (models_[i].updateMesh())
        {
            updateMesh = true;
        }
    }

    oxideThickness_.relax();

    // Update variation of metal thickness
    forAll(models_, i)
    {
        const label patchID(patchIDs_[i]);

        models_[i].updateDMetalThickness
        (
            oxideThickness_, DMetalThickness_, patchID
        );
    }

    if (updateMesh && (currentTimeIndex_ != mesh_.time().timeIndex()))
    {
        currentTimeIndex_ = mesh_.time().timeIndex();

        // Do mesh changes (use inflation - put new points in topoChangeMap)
        autoPtr<mapPolyMesh> topoChangeMap = polyTopoChanger_->changeMesh(true);

        if (topoChangeMap.valid())
        {
            pointField newPoints = topoChangeMap().preMotionPoints();

            mesh_.movePoints(newPoints);
            mesh_.topoChanging(true);
        }
        else
        {
            mesh_.topoChanging(false);
        }

        this->updateMesh();
    }
}


// ************************************************************************* //
