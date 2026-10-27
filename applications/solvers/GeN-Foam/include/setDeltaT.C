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

#include "setDeltaT.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

void Foam::setDeltaT(Time& runTime, PtrList<solver>& solvers)
{
    // With adjustTimeStep, Time starts with the time step stored in the start
    // time (uniform/time), if any, else with the controlDict deltaT. By
    // default the run starts with the smaller of the two, so that a transient
    // started from a steady state begins with the controlDict deltaT. With
    // useStoredDeltaT, a run whose start time has a stored time step (a
    // restart) keeps it, and continues the time-step sequence of the
    // interrupted run. (Without adjustTimeStep, Time does not read the stored
    // step: the run uses the controlDict deltaT in both cases)
    if
    (
        runTime.controlDict().getOrDefault<bool>("useStoredDeltaT", false)
     && runTime.controlDict().getOrDefault<bool>("adjustTimeStep", false)
    )
    {
        const IOdictionary timeDict
        (
            IOobject
            (
                "time",
                runTime.timeName(),
                "uniform",
                runTime,
                IOobject::READ_IF_PRESENT,
                IOobject::NO_WRITE,
                IOobject::NO_REGISTER
            )
        );

        if (timeDict.found("deltaT"))
        {
            Info<< "useStoredDeltaT: starting with the stored time step "
                << runTime.deltaTValue() << nl << endl;

            return;
        }
    }

    runTime.setDeltaT
    (
        min
        (
            runTime.deltaTValue(),
            runTime.controlDict().get<scalar>("deltaT")
        )
    );
}


void Foam::adjustDeltaT(Time& runTime, PtrList<solver>& solvers)
{
    // Update the time-step limited by the solvers maxDeltaT
    if (runTime.controlDict().lookupOrDefault("adjustTimeStep", false))
    {
        scalar deltaT = VGREAT;

        forAll(solvers, i)
        {
            deltaT = min(deltaT, solvers[i].maxDeltaT());
        }

        deltaT = max
        (
            deltaT, runTime.controlDict().lookupOrDefault("minDeltaT", VSMALL)
        );

        if (deltaT < ROOTVGREAT)
        {
            runTime.setDeltaT
            (
               min
                (
                    solver::deltaTFactor_ * runTime.deltaTValue(),
                    deltaT
                )
            );
            Info<< "deltaT = " << runTime.deltaTValue() << endl;
        }
    }
}


// ************************************************************************* //
