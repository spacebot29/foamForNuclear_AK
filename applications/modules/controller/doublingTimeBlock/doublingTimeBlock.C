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

#include "doublingTimeBlock.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace logicBlocks
{
    defineTypeNameAndDebug(doublingTimeBlock, 0);
    addToRunTimeSelectionTable
    (
        logicBlock,
        doublingTimeBlock,
        dictionary
    );
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::logicBlocks::doublingTimeBlock::doublingTimeBlock
(
    dynamicFvMesh& mesh,
    const dictionary& dict,
    IOdictionary& controllerState
)
:
    logicBlock(mesh, dict, controllerState),
    newInputValue_(0),
    oldInputValue_(0),
    oldTimeIndex_(-1),
    residual_(0)
{
    if (controllerState_.found(name_))
    {
        oldInputValue_ = controllerState_
            .subDict(name_)
            .lookupOrDefault<scalar>("oldInputValue", getInputValue());
    }
}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

// Solve according to flags
void Foam::logicBlocks::doublingTimeBlock::correct()
{
    if (oldTimeIndex_ != runTime().timeIndex())
    {
        // Start a new time step
        oldTimeIndex_ = runTime().timeIndex();
        oldInputValue_ = newInputValue_;
    }

    const scalar dt(runTime().deltaTValue());
    newInputValue_ = getInputValue();

    // Compute
    if (
        newInputValue_ != oldInputValue_
        && oldInputValue_ > 0
        && newInputValue_ > 0
    )
    {
        outputValue_ = log(2.0) * dt / (log(newInputValue_) - log(oldInputValue_));
    }
    else
    {
        outputValue_ = GREAT;
    }


    // Print
    Info<< "doublingTime " << name_ << nl
        << tab << "Input:  " << inputField_ << " = " << newInputValue_ << nl
        << tab << "Output: " << outputField_ << " = " << outputValue_
        << endl;

    // Write on disk
    dictionary tmpDict;
    tmpDict.set("oldInputValue", oldInputValue_);

    controllerState_.set(inputField_, newInputValue_);
    controllerState_.set(name_, tmpDict);
}


Foam::scalar Foam::logicBlocks::doublingTimeBlock::maxDeltaT()
{
    return GREAT;
}


// ************************************************************************* //