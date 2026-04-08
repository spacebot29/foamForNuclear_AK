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

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "loop.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace solvers
{
    defineTypeNameAndDebug(loop, 0);
    defineRunTimeSelectionTable(loop, Time);
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::solvers::loop::loop
(
    const word& name,
    const Time& runTime
)
:
    IOdictionary
    (
        IOobject
        (
            "regionsDict",
            runTime.system(),
            runTime.db(),
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    ),
    loopName_(name),
    runTime_(runTime),
    meshHandler_(nullptr)
{}


// * * * * * * * * * * * * * * * * Selectors * * * * * * * * * * * * * * * * //

Foam::autoPtr<Foam::solvers::loop> Foam::solvers::loop::New
(
    const word& loopType,
    const word& loopName,
    const Time& runTime
)
{
    auto* ctorPtr = TimeConstructorTable(loopType);

    if (!ctorPtr)
    {
        FatalErrorInFunction
            << "Unknown loop type " << loopType
            << nl << nl
            << "Valid loop types are:" << nl
            << TimeConstructorTablePtr_->sortedToc()
            << exit(FatalError);
    }

    return autoPtr<loop>(ctorPtr(loopName, runTime));
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::solvers::loop::setChildren
(
    UPtrList<physicsBlock>& children,
    const wordList& childNames,
    const wordList& singlePhysicsChildNames
)
{
    children_.transfer(children);
    childNames_ = childNames;
    singlePhysicsChildNames_ = singlePhysicsChildNames;
}


void Foam::solvers::loop::correctBaffleLessFields()
{
    forAll(children_, i)
    {
        children_[i].correctBaffleLessFields();
    }
}


scalar Foam::solvers::loop::maxDeltaT()
{
    scalar result = VGREAT;
    forAll(children_, i)
    {
        result = min(result, children_[i].maxDeltaT());
    }
    return result;
}


scalar Foam::solvers::loop::getResidual()
{
    scalar residual = 0;
    forAll(children_, i)
    {
        residual = max(residual, children_[i].getResidual());
    }
    return residual;
}


// ************************************************************************* //
