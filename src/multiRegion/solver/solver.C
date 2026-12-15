/*---------------------------------------------------------------------------*\
|       ______          _   __           ______                               |
|      / ____/  ___    / | / /          / ____/  ____   ____ _   ____ ___     |
|     / / __   / _ \  /  |/ /  ______  / /_     / __ \ / __ `/  / __ `__ \    |
|    / /_/ /  /  __/ / /|  /  /_____/ / __/    / /_/ // /_/ /  / / / / / /    |
|    \____/   \___/ /_/ |_/          /_/       \____/ \__,_/  /_/ /_/ /_/     |
|    Copyright (C) 2015 - 2022 EPFL                                           |
|                                                                             |
|    Built on OpenFOAM v2512                                                  |
|    Copyright 2011-2016 OpenFOAM Foundation, 2017-2025 OpenCFD Ltd.          |
-------------------------------------------------------------------------------
License
    This file is part of GeN-Foam.

    GeN-Foam is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 2 of the License, or (at your
    option) any later version.

    GeN-Foam is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    This offering is not approved or endorsed by the OpenFOAM Foundation nor
    OpenCFD Limited, producer and distributor of the OpenFOAM(R)software via
    www.openfoam.com, and owner of the OPENFOAM(R) and OpenCFD(R) trademarks.

    This particular snippet of code is developed according to the developer's
    knowledge and experience in OpenFOAM. The users should be aware that
    there is a chance of bugs in the code, though we've thoroughly test it.
    The source code may not be in the OpenFOAM coding style, and it might not
    be making use of inheritance of classes to full extent.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "solver.H"
#include "localEulerDdtScheme.H"
#include "IOdictionary.H"
#include "volFields.H"
#include "pointFields.H"
#include "volPointInterpolation.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(solver, 0);
    defineRunTimeSelectionTable(solver, dynamicFvMesh);
}


// TODO: what is this scalar?
Foam::scalar Foam::solver::deltaTFactor_ = 1.2;


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

bool Foam::solver::writeData(Ostream&) const
{
    NotImplemented;
    return false;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::solver::solver(dynamicFvMesh& mesh)
:
    regIOobject
    (
        IOobject
        (
            typeName,
            mesh.time().timeName(),
            mesh
        )
    ),
    mesh_(mesh),
    runTime_(mesh.time()),
    steady_(mesh.schemes().steady()),
    LTS_(fv::localEulerDdt::enabled(mesh))
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::solver::~solver()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::solver::deformMesh()
{
    // Read at every call, as the other readers of regionsDict
    const IOdictionary regionsDict
    (
        IOobject
        (
            "regionsDict",
            runTime_.system(),
            runTime_,
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE
        )
    );

    if (!regionsDict.found("meshDeformation"))
    {
        return;
    }

    const dictionary& deformDict = regionsDict.subDict("meshDeformation");

    if (!deformDict.found(mesh_.name(), keyType::LITERAL))
    {
        return;
    }

    const dictionary& regionDict =
        deformDict.subDict(mesh_.name(), keyType::LITERAL);

    const word dispName(regionDict.get<word>("displacementField"));

    const volVectorField* dispPtr = mesh_.findObject<volVectorField>(dispName);

    if (!dispPtr)
    {
        FatalIOErrorInFunction(regionDict)
            << "meshDeformation in system/regionsDict moves region "
            << mesh_.name() << " with the displacement field " << dispName
            << ", but the region has no volVectorField " << dispName
            << " (the neutronics solver pointKinetics creates none)." << nl
            << "volVectorFields of region " << mesh_.name() << ": "
            << mesh_.sortedNames<volVectorField>()
            << exit(FatalIOError);
    }

    // The undeformed points, from the constant instance: the mesh of a
    // restarted run holds the deformed points written at its start time
    if (!undeformedPointsPtr_)
    {
        undeformedPointsPtr_.reset
        (
            new pointIOField
            (
                IOobject
                (
                    "points",
                    runTime_.constant(),
                    polyMesh::meshSubDir,
                    mesh_,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE,
                    IOobject::NO_REGISTER
                )
            )
        );

        if (undeformedPointsPtr_->size() != mesh_.nPoints())
        {
            FatalErrorInFunction
                << "meshDeformation of region " << mesh_.name() << ": "
                << undeformedPointsPtr_->objectPath() << " has "
                << undeformedPointsPtr_->size() << " points, the mesh "
                << mesh_.nPoints()
                << exit(FatalError);
        }
    }

    const tmp<pointVectorField> pointDisp
    (
        volPointInterpolation::New(mesh_).interpolate(*dispPtr)
    );

    mesh_.movePoints(undeformedPointsPtr_() + pointDisp().internalField());

    Info<< "Deforming " << mesh_.name()
        << " mesh according to displacement field " << dispName << endl;
}


// ************************************************************************* //
