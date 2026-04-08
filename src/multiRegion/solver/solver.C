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
#include "volPointInterpolation.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(solver, 0);
    defineRunTimeSelectionTable(solver, dynamicFvMesh);
}


// Factor by which the time-step is allowed to grow each step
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
    LTS_(fv::localEulerDdt::enabled(mesh)),
    originalPoints_(mesh.points())
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::solver::~solver()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::solver::execute()
{
    deformMesh();
    correctPhysics();
    correctBaffleLessFields();
}


template<class Type>
void Foam::solver::correctBaffleLessField
(
    const word& fieldName,
    fvMesh& baffleLessMesh
)
{
    typedef GeometricField<Type, fvPatchField, volMesh> VolFieldType;

    if (mesh_.foundObject<VolFieldType>(fieldName))
    {
        VolFieldType& field =
            baffleLessMesh.lookupObjectRef<VolFieldType>(fieldName+".baffleLess");
        field.primitiveFieldRef() =
            mesh_.lookupObject<VolFieldType>(fieldName).primitiveField();
        field.correctBoundaryConditions();
    }
}


void Foam::solver::correctBaffleLessFields()
{
    if (mesh_.time().controlDict().found("removeBaffles"))
    {
        const dictionary& removeBafflesDict =
            mesh_.time().controlDict().subDict("removeBaffles");

        if (removeBafflesDict.getOrDefault<bool>(mesh_.name(), false))
        {
            const IOdictionary couplingDict
            (
                IOobject
                (
                    "regionsDict",
                    runTime_.time().system(),
                    runTime_.db(),
                    IOobject::READ_IF_PRESENT,
                    IOobject::NO_WRITE
                )
            );

            const dictionary mappingDict(couplingDict.subDict("mappings"));
            const wordList regions(mappingDict.toc());

            forAll(regions, regioni)
            {
                if (regions[regioni] != mesh_.name())
                {
                    const dictionary regionFromDict
                    (
                        mappingDict.subDict(regions[regioni])
                    );
                    const wordList regionsFrom(regionFromDict.toc());

                    forAll(regionsFrom, regionFromi)
                    {
                        if (regionsFrom[regionFromi] == mesh_.name())
                        {
                            const wordList fieldsList
                            (
                                regionFromDict
                                    .subDict(regionsFrom[regionFromi])
                                    .get<wordList>("sourceFields")
                            );

                            fvMesh& baffleLessMesh = const_cast<fvMesh&>
                            (
                                mesh_.time().lookupObject<fvMesh>
                                (
                                    mesh_.name()+".baffleLess"
                                )
                            );

                            forAll(fieldsList, fieldi)
                            {
                                correctBaffleLessField<scalar>
                                (
                                    fieldsList[fieldi], baffleLessMesh
                                );
                                correctBaffleLessField<vector>
                                (
                                    fieldsList[fieldi], baffleLessMesh
                                );
                                correctBaffleLessField<tensor>
                                (
                                    fieldsList[fieldi], baffleLessMesh
                                );
                                correctBaffleLessField<symmTensor>
                                (
                                    fieldsList[fieldi], baffleLessMesh
                                );
                                correctBaffleLessField<sphericalTensor>
                                (
                                    fieldsList[fieldi], baffleLessMesh
                                );
                            }
                        }
                    }
                }
            }
        }
    }
}


void Foam::solver::deformMesh()
{
    const IOdictionary couplingDict
    (
        IOobject
        (
            "regionsDict",
            runTime_.time().system(),
            runTime_.db(),
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE
        )
    );

    if (couplingDict.found("meshDeformation"))
    {
        const dictionary deformDict(couplingDict.subDict("meshDeformation"));
        const wordList regions(deformDict.toc());

        forAll(regions, regioni)
        {
            if (regions[regioni] == mesh_.name())
            {
                const volPointInterpolation& meshPointInterpolation =
                    volPointInterpolation::New(mesh_);

                tmp<pointVectorField> meshPointsDisplacement =
                    meshPointInterpolation.interpolate
                    (
                        mesh_.lookupObject<volVectorField>
                        (
                            deformDict.subDict(mesh_.name())
                                .get<word>("displacementField")
                        )
                    );

                tmp<pointField> displacedPoints =
                    originalPoints_ + meshPointsDisplacement->internalField();

                mesh_.movePoints(displacedPoints);
            }
        }
    }
}


// ************************************************************************* //
