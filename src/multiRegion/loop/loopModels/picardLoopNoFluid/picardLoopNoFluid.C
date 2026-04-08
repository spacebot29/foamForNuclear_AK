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

#include "picardLoopNoFluid.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace solvers
{
    defineTypeNameAndDebug(picardLoopNoFluid, 0);
    addToRunTimeSelectionTable(loop, picardLoopNoFluid, Time);
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::solvers::picardLoopNoFluid::picardLoopNoFluid
(
    const word& name,
    const Time& runTime
)
:
    loop(name, runTime),
    maxResidual_(0),
    maxIterations_(0),
    couplingStartTime_(0)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::solvers::picardLoopNoFluid::readConfig(const dictionary& loopDict)
{
    maxResidual_      = loopDict.get<scalar>("maxResidual");
    maxIterations_    = loopDict.get<label>("maxIterations");
    couplingStartTime_ = loopDict.getOrDefault<scalar>("couplingStartTime", 0);
}


void Foam::solvers::picardLoopNoFluid::correctPhysics()
{
    scalar iterN(0);
    scalar residual(0);

    // Full solve on all children for the first iteration
    if (runTime_.value() >= couplingStartTime_)
        meshHandler_->mapTheseFields(runTime_, singlePhysicsChildNames_);

    forAll(children_, i)
    {
        children_[i].execute();
    }

    forAll(children_, i)
    {
        // Use thermal residual if the child is a solver, overall residual otherwise
        solver* solverPtr = dynamic_cast<solver*>(&children_[i]);
        residual = max
        (
            residual,
            solverPtr ? solverPtr->getThermalResidual() : children_[i].getResidual()
        );
    }

    ++iterN;

    // Subsequent iterations: tight-coupling only (energy, no fluid mechanics)
    while (residual > maxResidual_ && iterN < (maxIterations_ - 1))
    {
        residual = 0;

        if (runTime_.value() >= couplingStartTime_)
            meshHandler_->mapTheseFields(runTime_, singlePhysicsChildNames_);

        forAll(children_, i)
        {
            solver* solverPtr = dynamic_cast<solver*>(&children_[i]);
            if (solverPtr)
            {
                // For plain solvers: tight-coupling solve (energy only for TH solvers)
                solverPtr->deformMesh();
                solverPtr->correctTightlyCoupledPhysics();
                solverPtr->correctBaffleLessFields();
            }
            else
            {
                // For nested loops: full execute
                children_[i].execute();
            }
        }

        forAll(children_, i)
        {
            solver* solverPtr = dynamic_cast<solver*>(&children_[i]);
            residual = max
            (
                residual,
                solverPtr ? solverPtr->getThermalResidual() : children_[i].getResidual()
            );
        }

        ++iterN;

        if (residual < maxResidual_)
            Info<< nl
                << "Multiphysics loop " << loopName_
                << " converged after " << iterN << " iterations"
                << nl << endl;
    }
}


// ************************************************************************* //
