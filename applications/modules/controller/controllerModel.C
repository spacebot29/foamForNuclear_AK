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

#include "controllerModel.H"
#include "addToRunTimeSelectionTable.H"
#include "zeroGradientFvPatchFields.H"
#include "fvmSup.H"
#include "mergeOrSplitBaffles.H"


// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace solvers
{
    defineTypeNameAndDebug(controllerModel, 0);
    addToRunTimeSelectionTable
    (
        solver,
        controllerModel,
        dynamicFvMesh
    );
}
}

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::solvers::controllerModel::controllerModel
(
    dynamicFvMesh& mesh
)
:
    solver(mesh),
    IOdictionary
    (
        IOobject
        (
            "controllerProperties",
            mesh.time().constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    ),
    controllerState_
    (
        IOobject
        (
            "controllerState",
            mesh_.time().timeName(),
            "uniform",
            mesh_.time(),
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        )
    ),
    // pTarget_(controllerState_.lookupOrDefault("power", 1.0)),
    // pTotOld_(pTarget_),
    logicBlocks_(0),
    inputFields_(0),
    outputFields_(0),
    // eigenvaluecontrollerModel_
    // (
    //     IOdictionary::lookupOrDefault("eigenvaluecontrollerModel", false)
    // )
    residual_(0)
{
    if (!IOdictionary::found("logicBlocks"))
    {
        FatalIOErrorInFunction(runTime().constant())
            << "logicBlocks dict missing from "
            << IOdictionary::name()
            << exit(FatalIOError);
    }

    const dictionary& logicBlocksDict = IOdictionary::subDict("logicBlocks");

    const wordList logicBlockNames(logicBlocksDict.toc());

    logicBlocks_.setSize(logicBlockNames.size());

    forAll(logicBlockNames, blockI)
    {
        const dictionary& blockFromDict(logicBlocksDict.subDict(logicBlockNames[blockI]));

        const word logicBlockName(logicBlockNames[blockI]);
        const word& logicBlockType(blockFromDict.get<word>("type"));

        Info<< "Create logicBlock " << logicBlockName
            << " of type " << logicBlockType
            << endl;

        logicBlocks_.set
        (
            blockI,
            logicBlock::New
            (
                logicBlockType,
                mesh_,
                blockFromDict,
                controllerState_
            )
        );
    }


    #include "createControllerFields.H"
}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::solvers::controllerModel::correctPhysics()
{
    Info<< "Solve controllerModel" << endl;

    forAll(logicBlocks_, blockI)
    {
        logicBlocks_[blockI].correct();
        logicBlocks_[blockI].writeOutputValue();
    }
}


void Foam::solvers::controllerModel::correctBaffleLessFields()
{
    if (mesh_.time().controlDict().found("removeBaffles"))
    {
        const dictionary& removeBafflesDict = mesh_.time().controlDict().subDict("removeBaffles");

        if (removeBafflesDict.get<bool>(mesh_.name()))
        {
            const IOdictionary couplingDict
            (
                IOobject
                (
                    "regionsDict",
                    runTime().time().system(),
                    runTime().db(),
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                )
            );

            // Lookup for the fields that need to be mapped FROM this mesh
            const dictionary mappingDict(couplingDict.subDict("mappings"));
            // Loop on every region that is not this one and look for the fields
            // in "sourceFields"
            const wordList regions(mappingDict.toc());

            forAll(regions, regioni)
            {
                // Look for other regions
                if (regions[regioni] != mesh_.name())
                {
                    const dictionary regionFromDict(mappingDict.subDict(regions[regioni]));
                    const wordList regionsFrom(regionFromDict.toc());
                    forAll(regionsFrom, regionFromi)
                    {
                        if (regionsFrom[regionFromi] == mesh_.name())
                        {
                            // list of fields to create
                            const wordList fieldsList
                            (
                                regionFromDict.subDict(regionsFrom[regionFromi]).get<wordList>("sourceFields")
                            );

                            fvMesh& baffleLessMesh = const_cast<fvMesh&>
                            (
                                mesh_.time().lookupObject<fvMesh>(mesh_.name()+".baffleLess")
                            );
                            forAll(fieldsList, fieldi)
                            {
                                correctBaffleLessField<scalar>(fieldsList[fieldi], baffleLessMesh);
                                correctBaffleLessField<vector>(fieldsList[fieldi], baffleLessMesh);
                                correctBaffleLessField<tensor>(fieldsList[fieldi], baffleLessMesh);
                                correctBaffleLessField<symmTensor>(fieldsList[fieldi], baffleLessMesh);
                                correctBaffleLessField<sphericalTensor>(fieldsList[fieldi], baffleLessMesh);
                            }
                        }
                    }
                }
            }
        }
    }
}


template<class Type>
void Foam::solvers::controllerModel::correctBaffleLessField
(
    word fieldName,
    fvMesh& baffleLessMesh
)
{
    typedef GeometricField<Type, fvPatchField, volMesh> VolFieldType;

    if (mesh_.foundObject<VolFieldType>(fieldName))
    {
        VolFieldType& field = baffleLessMesh.lookupObjectRef<VolFieldType>(fieldName+".baffleLess");
        field.primitiveFieldRef() = mesh_.lookupObject<VolFieldType>(fieldName).primitiveField();
        field.correctBoundaryConditions();
    }
}


Foam::scalar Foam::solvers::controllerModel::maxDeltaT()
{
    scalar newDeltaT(GREAT);

    forAll(logicBlocks_, blockI)
    {
        newDeltaT = min(newDeltaT, logicBlocks_[blockI].maxDeltaT());
    }

    return newDeltaT;
}


// ************************************************************************* //
