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

#include "logicBlock.H"
#include "mixedFvPatchField.H"


// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(logicBlock, 0);
    defineRunTimeSelectionTable(logicBlock, dictionary);
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

bool Foam::logicBlock::writeData(Ostream&) const
{
    NotImplemented;
    return false;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::logicBlock::logicBlock
(
    dynamicFvMesh& mesh,
    const dictionary& dict,
    IOdictionary& controllerState
)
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
    dict_(dict),
    controllerState_(controllerState),
    name_(dict.dictName()),
    inputRegionType_(dict_.lookupOrDefault<word>("inputRegionType", "")),
    inputRegionTypes_(0),
    inputField_(dict_.lookupOrDefault<word>("inputField", "")),
    inputFields_(0),
    inputCellZone_(0),
    inputCellZones_(0),
    outputRegionType_(dict_.get<word>("outputRegionType")),
    outputField_(dict_.get<word>("outputField")),
    outputValue_(0),
    outputCellZone_(0),
    isMultipleInputs_(false)
{
    if (dict_.found("inputFields") && dict_.found("inputField"))
    {
        FatalIOErrorInFunction(runTime_.constant())
            << "Choose either 'inputField' or 'inputFields'"
            << exit(FatalIOError);
    }
    else if (dict_.found("inputFields") && !dict_.found("inputField"))
    {
        inputFields_ = dict_.get<wordList>("inputFields");
        inputRegionTypes_ = dict_.get<wordList>("inputRegionTypes");
        isMultipleInputs_ = true;
    }


    const cellZoneMesh& cellZones(mesh_.cellZones());
    // const faceZoneMesh& faceZones(mesh_.faceZones());

    if (isMultipleInputs_)
    {
        inputCellZones_.setSize(inputRegionTypes_.size());

        const wordList zoneNames(dict_.get<wordList>("inputRegionNames"));

        forAll(inputFields_, inputI)
        {
            if (inputRegionTypes_[inputI] == "cellZone")
            {
                const labelList& cellIds(cellZones[zoneNames[inputI]]);

                for (label cellI : cellIds)
                {
                    inputCellZones_[inputI].append(cellI);
                }
            }
            // else if (inputRegionTypes_[inputI] == "faceZone")
            // {
            //     const labelList& faceIds(faceZones[zoneNames[inputI]]);

            //     for (label faceI : faceIds)
            //     {
            //         inputCellZones_[inputI].append(faceI);
            //     }
            // }
        }
    }
    else
    {
        if (inputRegionType_ == "cellZone")
        {
            const word cellZoneName(dict_.get<word>("inputRegionName"));
            const labelList& cellIds(cellZones[cellZoneName]);

            for (label cellI : cellIds)
            {
                inputCellZone_.append(cellI);
            }
        }
        // else if (inputRegionType_ == "faceZone")
        // {
        //     const word zoneName(dict_.get<word>("inputRegionName"));
        //     const labelList& faceIds(faceZones[zoneName]);

        //     for (label faceI : faceIds)
        //     {
        //         inputCellZone_.append(faceI);
        //     }
        // }
    }

    if (outputRegionType_ == "cellZone")
    {
        const word cellZoneName(dict_.get<word>("outputRegionName"));
        const labelList& cellIds(cellZones[cellZoneName]);

        for (label cellI : cellIds)
        {
            outputCellZone_.append(cellI);
        }
    }
    // else if (outputRegionType_ == "faceZone")
    // {
    //     const word zoneName(dict_.get<word>("outputRegionName"));
    //     const labelList& faceIds(faceZones[zoneName]);

    //     for (label faceI : faceIds)
    //     {
    //         outputCellZone_.append(faceI);
    //     }
    // }

    if (controllerState_.found(outputField_))
    {
        outputValue_ = controllerState_.get<scalar>(outputField_);
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::logicBlock::~logicBlock()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //


Foam::scalar Foam::logicBlock::getInputValue() const
{
    if (inputRegionType_ == "uniform")
    {
        return(controllerState_.get<scalar>(inputField_));
    }
    else if (inputRegionType_ == "cellZone")
    {
        scalarField Vi(mesh_.V(), inputCellZone_);

        const volScalarField& field(mesh_.lookupObject<volScalarField>(inputField_));

        scalar total(0);
        forAll(inputCellZone_, cellI)
        {
            total += field[inputCellZone_[cellI]] * Vi[cellI];
        }

        return(total / gSum(Vi));
    }
    else if (inputRegionType_ == "faceZone")
    {
        // label faceI(inputCellZone_[0]);
        const word zoneName(dict_.get<word>("inputRegionName"));
        label patchId = mesh_.boundaryMesh().findPatchID(zoneName);

        return
        (
            gAverage(mesh_.lookupObject<volScalarField>(inputField_).boundaryField()[patchId])
        );
    }
    else
    {
        FatalIOErrorInFunction(runTime_.constant())
            << "Available types 'uniform' or 'cellZone'"
            << exit(FatalIOError);
    }

    return(0);
}


Foam::scalarList Foam::logicBlock::getInputValues() const
{
    scalarList values(inputFields_.size());

    forAll(inputFields_, inputI)
    {
        if (inputRegionTypes_[inputI] == "uniform")
        {
            values[inputI] = controllerState_.get<scalar>(inputFields_[inputI]);
        }
        else if (inputRegionTypes_[inputI] == "cellZone")
        {
            // label cellI(inputCellZones_[inputI][0]);

            // values[inputI] = mesh_.lookupObject<volScalarField>(inputFields_[inputI])[cellI];


            scalarField Vi(mesh_.V(), inputCellZones_[inputI]);

            const volScalarField& field(mesh_.lookupObject<volScalarField>(inputFields_[inputI]));

            scalar total(0);
            forAll(inputCellZones_[inputI], cellI)
            {
                total += field[inputCellZones_[inputI][cellI]] * Vi[cellI];
            }

            values[inputI] = total / gSum(Vi);
        }
        else if (inputRegionTypes_[inputI] == "faceZone")
        {
            // label faceI(inputCellZones_[inputI][0]);

            const word zoneName(dict_.get<wordList>("inputRegionNames")[inputI]);
            label patchId = mesh_.boundaryMesh().findPatchID(zoneName);

            values[inputI] = gAverage(mesh_.lookupObject<volScalarField>(inputFields_[inputI]).boundaryField()[patchId]);
        }
    }

    return(values);
}


void Foam::logicBlock::writeOutputValue()
{
    controllerState_.set(outputField_, outputValue_);

    if (outputRegionType_ == "uniform")
    {
        // Do nothing
    }
    else if (outputRegionType_ == "cellZone")
    {
        volScalarField& field = const_cast<volScalarField&>
        (
            mesh_.lookupObject<volScalarField>(outputField_)
        );

        for (label cellI : outputCellZone_)
        {
            field[cellI] = outputValue_;
        }
    }
    else if (outputRegionType_ == "faceZone")
    {
        const word zoneName(dict_.get<word>("outputRegionName"));
        label patchId = mesh_.boundaryMesh().findPatchID(zoneName);

        fvPatchScalarField& field = const_cast<fvPatchScalarField&>
        (
            mesh_.lookupObject<volScalarField>(outputField_).boundaryField()[patchId]
        );

        forAll(field, faceI)
        {
            field[faceI] = outputValue_;
        }
    }
    else
    {
        FatalIOErrorInFunction(runTime_.constant())
            << "Available types 'uniform' or 'cellZone' or 'faceZone'"
            << exit(FatalIOError);
    }
}


// ************************************************************************* //
