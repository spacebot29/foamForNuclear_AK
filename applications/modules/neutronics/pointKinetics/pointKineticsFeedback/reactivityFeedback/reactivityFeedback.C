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

#include "reactivityFeedback.H"
#include "volFields.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace neutronicsModels
{
    defineTypeNameAndDebug(reactivityFeedback, 0);
    defineRunTimeSelectionTable(reactivityFeedback, dictionary);
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::neutronicsModels::reactivityFeedback::reactivityFeedback
(
    const word& name
)
:
    name_(name),
    reactivity_(0.0)
{}


// * * * * * * * * * * * * * * * * Selectors * * * * * * * * * * * * * * * //

Foam::autoPtr<Foam::neutronicsModels::reactivityFeedback>
Foam::neutronicsModels::reactivityFeedback::New
(
    const word& name,
    const dictionary& dict,
    pointKineticsFeedback& feedback
)
{
    const word modelType(dict.get<word>("type"));

    auto* ctorPtr = dictionaryConstructorTable(modelType);

    if (!ctorPtr)
    {
        FatalIOErrorInLookup
        (
            dict,
            "reactivityFeedback",
            modelType,
            *dictionaryConstructorTablePtr_
        ) << exit(FatalIOError);
    }

    return autoPtr<reactivityFeedback>(ctorPtr(name, dict, feedback));
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::neutronicsModels::reactivityFeedback::correct
(
    const volScalarField& weight
)
{}


void Foam::neutronicsModels::reactivityFeedback::readReference
(
    const dictionary& reactorState
)
{}


void Foam::neutronicsModels::reactivityFeedback::writeReference
(
    dictionary& reactorState
) const
{}


Foam::scalar Foam::neutronicsModels::reactivityFeedback::evaluate()
{
    reactivity_ = calcReactivity();
    return reactivity_;
}


void Foam::neutronicsModels::reactivityFeedback::writeRestartState
(
    dictionary& reactorState
) const
{}


void Foam::neutronicsModels::reactivityFeedback::writeState
(
    Ostream& os
) const
{}


// ************************************************************************* //
