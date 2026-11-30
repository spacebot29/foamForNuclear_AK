/*--------------------------------------------------------------------------*\
|       ______ ______ _   __    |                                            |
|      / ____// ____// | / /    | foamForNuclear                             |
|     / /_   / /_   /  |/ /     | Website: https://gitlab.com/foamForNuclear |
|    / __/  / __/  / /|  /      |                                            |
|   /_/    /_/    /_/ |_/       |                                            |
|  Copyright (C) 2015 - 2022 EPFL                                            |
|                                                                            |
|  Built on OpenFOAM v2512                                                   |
|  Copyright 2011-2016 OpenFOAM Foundation, 2017-2025 OpenCFD Ltd.           |
------------------------------------------------------------------------------
License
    This file is part of foamForNuclear.

    foamForNuclear is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 2 of the License, or (at your
    option) any later version.

    foamForNuclear is distributed in the hope that it will be useful, but WITHOUT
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

#include "fieldAverageFeedback.H"
#include "pointKineticsFeedback.H"
#include "IOdictionary.H"

// * * * * * * * * * * * * * * * Local Functions * * * * * * * * * * * * * * //

namespace
{

//- Region from which a mapping of regionsDict fills the field fieldName of
//  mesh (fieldName in mappings/<region of mesh>/<region>/targetFields);
//  empty if none. regionsDict is read at every call, as the other readers
//  of regionsDict do
Foam::word mappingSource(const Foam::fvMesh& mesh, const Foam::word& fieldName)
{
    using namespace Foam;

    const IOdictionary regionsDict
    (
        IOobject
        (
            "regionsDict",
            mesh.time().system(),
            mesh.time(),
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE,
            IOobject::NO_REGISTER
        )
    );

    const dictionary* mappingsPtr(regionsDict.findDict("mappings"));
    const dictionary* targetPtr
    (
        mappingsPtr ? mappingsPtr->findDict(mesh.name()) : nullptr
    );

    if (targetPtr)
    {
        for (const entry& source : *targetPtr)
        {
            const dictionary* sourcePtr(source.dictPtr());

            if
            (
                sourcePtr
             && sourcePtr->getOrDefault<wordList>
                (
                    "targetFields",
                    wordList()
                ).found(fieldName)
            )
            {
                return source.keyword();
            }
        }
    }

    return word::null;
}


//- The field fieldName of the term termName (entries dict) when mesh has
//  no object of this name: dimensionless, 0, zero-gradient patches, read
//  from the start time if present and written. The mappings of regionsDict
//  fill only existing fields, and they run after the solvers are built.
//  Empty when mesh has the field; FatalIOError when mesh has an object of
//  this name that is not a volScalarField, and when neither a file of the
//  start time nor a mapping of regionsDict gives the field (a misspelled
//  name would give a field of zeros)
Foam::autoPtr<Foam::volScalarField> newField
(
    const Foam::fvMesh& mesh,
    const Foam::word& fieldName,
    const Foam::word& termName,
    const Foam::dictionary& dict
)
{
    using namespace Foam;

    if (mesh.foundObject<volScalarField>(fieldName))
    {
        return nullptr;
    }

    if (mesh.foundObject<regIOobject>(fieldName))
    {
        FatalIOErrorInFunction(dict)
            << "Field " << fieldName << " of the reactivity term " << termName
            << " is not a volScalarField of region " << mesh.name()
            << exit(FatalIOError);
    }

    const IOobject io
    (
        fieldName,
        mesh.time().timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    );

    // The test of the field constructor for reading the file
    const bool fromFile(IOobject(io).typeHeaderOk<volScalarField>(true));
    const word source(mappingSource(mesh, fieldName));

    if (!fromFile && source.empty())
    {
        FatalIOErrorInFunction(dict)
            << "Field " << fieldName << " of the reactivity term " << termName
            << " is not a field of region " << mesh.name() << ", the start"
            << " time " << mesh.time().timeName() << " has no file of this"
            << " name and no mapping of regionsDict (mappings/"
            << mesh.name() << "/<region>/targetFields) fills it. Fields of"
            << " region " << mesh.name() << ": "
            << flatOutput(mesh.sortedNames<volScalarField>())
            << exit(FatalIOError);
    }

    Info<< "Reactivity term " << termName << ": field " << fieldName
        << " created in region " << mesh.name();

    if (fromFile)
    {
        Info<< ", read from time " << mesh.time().timeName();
    }
    else
    {
        Info<< ", 0 at the start";
    }

    if (!source.empty())
    {
        Info<< ", filled by the mapping from region " << source;
    }

    Info<< endl;

    return autoPtr<volScalarField>::New
    (
        io,
        mesh,
        dimensionedScalar(dimless, 0),
        fvPatchFieldBase::zeroGradientType()
    );
}

} // End anonymous namespace


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::neutronicsModels::fieldAverageFeedback::fieldAverageFeedback
(
    const word& name,
    const dictionary& dict,
    pointKineticsFeedback& feedback
)
:
    reactivityFeedback(name),
    feedback_(feedback),
    fieldPtr_
    (
        newField(feedback.mesh(), dict.get<word>("field"), name, dict)
    ),
    field_
    (
        fieldPtr_
      ? *fieldPtr_
      : feedback.mesh().lookupObject<volScalarField>(dict.get<word>("field"))
    ),
    zones_(dict.getOrDefault<wordList>("zones", wordList())),
    maski_(feedback.maskIndex(zones_)),
    referenceKey_(dict.getOrDefault<word>("referenceKey", name + "Ref")),
    average_(0.0),
    reference_(0.0)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::neutronicsModels::fieldAverageFeedback::correct
(
    const volScalarField& weight
)
{
    average_ = feedback_.weightedAverage(weight, field_, maski_);
}


void Foam::neutronicsModels::fieldAverageFeedback::readReference
(
    const dictionary& reactorState
)
{
    reference_ = reactorState.getOrDefault<scalar>(referenceKey_, average_);
}


void Foam::neutronicsModels::fieldAverageFeedback::writeReference
(
    dictionary& reactorState
) const
{
    // The reference is a scalar member: the entry of reactorState, which is
    // written with the fields, is set to it
    reactorState.set(referenceKey_, reference_);
}


void Foam::neutronicsModels::fieldAverageFeedback::writeState
(
    Ostream& os
) const
{
    os  << ", average " << average_ << ", reference " << reference_;
}


// ************************************************************************* //
