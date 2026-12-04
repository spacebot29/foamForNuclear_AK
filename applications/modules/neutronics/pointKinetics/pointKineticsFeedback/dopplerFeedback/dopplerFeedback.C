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

#include "dopplerFeedback.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace neutronicsModels
{
    defineTypeNameAndDebug(dopplerFeedback, 0);
    addToRunTimeSelectionTable
    (
        reactivityFeedback,
        dopplerFeedback,
        dictionary
    );
}
}

const Foam::Enum
<
    Foam::neutronicsModels::dopplerFeedback::dopplerLaw
>
Foam::neutronicsModels::dopplerFeedback::lawNames
({
    { dopplerLaw::log, "log" },
    { dopplerLaw::sqrt, "sqrt" },
});


// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

Foam::scalar Foam::neutronicsModels::dopplerFeedback::calcReactivity()
{
    // The log law limits the temperatures, which appear in a fraction
    if (law_ == dopplerLaw::log)
    {
        return
            -coefficient_
           *Foam::log(max(average(), SMALL)/max(reference(), SMALL));
    }

    // For thermal spectrum
    return coefficient_*(sqrt(average()) - sqrt(reference()));
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::neutronicsModels::dopplerFeedback::dopplerFeedback
(
    const word& name,
    const dictionary& dict,
    pointKineticsFeedback& feedback
)
:
    fieldAverageFeedback(name, dict, feedback),
    coefficient_(dict.get<scalar>("coefficient")),
    law_(lawNames.get("law", dict))
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::neutronicsModels::dopplerFeedback::readReference
(
    const dictionary& reactorState
)
{
    fieldAverageFeedback::readReference(reactorState);

    // A reference of 0 K comes from a field that no mapping fills before
    // the first solve or from a wrong entry of reactorState. The log law
    // divides by it; the sqrt law gives coefficient sqrt(T) instead of
    // coefficient (sqrt(T) - sqrt(T_ref)), without a message
    if (coefficient_ != 0 && reference() <= 0)
    {
        FatalIOErrorInFunction(reactorState)
            << "The reference temperature " << referenceKey() << " of the"
            << " reactivity term " << name() << " (law " << lawNames[law_]
            << ", set by fastNeutrons "
            << (law_ == dopplerLaw::log ? "true" : "false")
            << " of neutronicsProperties for the flat keywords; coefficient "
            << coefficient_ << ") is " << reference() << " K: the Doppler"
            << " term needs a positive reference temperature, whatever its"
            << " law. ";

        if (reactorState.found(referenceKey()))
        {
            FatalIOError
                << "It is the entry " << referenceKey() << " of reactorState:"
                << " set it to a positive temperature, or delete it so that"
                << " the reference is the average of " << field().name()
                << " at the first solve of the run (now " << average()
                << " K)";
        }
        else
        {
            FatalIOError
                << "Without an entry " << referenceKey() << " in"
                << " reactorState it is the average of " << field().name()
                << " at the first solve of the run (now " << average()
                << " K): map " << field().name() << " before the first"
                << " solve, or set " << referenceKey() << " in reactorState";
        }

        FatalIOError<< exit(FatalIOError);
    }
}


// ************************************************************************* //
