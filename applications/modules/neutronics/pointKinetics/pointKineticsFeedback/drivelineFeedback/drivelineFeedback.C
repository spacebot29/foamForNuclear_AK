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

#include "drivelineFeedback.H"
#include "interpolateReactivityMap.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace neutronicsModels
{
    defineTypeNameAndDebug(drivelineFeedback, 0);
    addToRunTimeSelectionTable
    (
        reactivityFeedback,
        drivelineFeedback,
        dictionary
    );
}
}


// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

Foam::scalar Foam::neutronicsModels::drivelineFeedback::calcReactivity()
{
    expansion_ = expansionCoefficient_*(average() - reference());

    // End values outside the map
    bool inRange(false);
    return interpolateReactivityMap(reactivityMap_, expansion_, true, inRange);
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::neutronicsModels::drivelineFeedback::drivelineFeedback
(
    const word& name,
    const dictionary& dict,
    pointKineticsFeedback& feedback
)
:
    fieldAverageFeedback(name, dict, feedback),
    expansionCoefficient_(dict.get<scalar>("expansionCoefficient")),
    reactivityMap_
    (
        dict.getOrDefault<List<Pair<scalar>>>
        (
            "reactivityMap",
            List<Pair<scalar>>()
        )
    ),
    expansion_(0.0)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::neutronicsModels::drivelineFeedback::writeState(Ostream& os) const
{
    fieldAverageFeedback::writeState(os);
    os  << ", expansion " << expansion_ << " m";
}


// ************************************************************************* //
