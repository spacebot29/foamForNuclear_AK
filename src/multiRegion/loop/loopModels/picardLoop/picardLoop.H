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

Class
    Foam::solvers::picardLoop

Description
    Generic tight-coupling loop: at each time-step it iterates over all
    child physicsBlocks (calling execute() on each) until the maximum
    inter-solver residual falls below maxResidual or maxIterations is reached.

    Any physicsBlock (solver or nested loop) can appear as a child.

\par Options

    \table
        Property          | Description                          | Req'd | Default
        maxIterations     | Maximum number of Picard iterations  | yes   |
        maxResidual       | Convergence threshold                | yes   |
        couplingStartTime | Delay coupling until this sim time   | no    | 0
    \endtable

Usage
    In system/regionsDict:

    \verbatim
    execution
    {
        myLoop
        {
            type          picardLoop;
            maxResidual   1e-5;
            maxIterations 10;
            sequence
            {
                fluidRegion;
                neutroRegion;
                solidRegion;
            }
        }
    }
    \endverbatim

SourceFiles
    picardLoop.C

\*---------------------------------------------------------------------------*/

#ifndef picardLoop_H
#define picardLoop_H

#include "loop.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace solvers
{

/*---------------------------------------------------------------------------*\
                        Class picardLoop Declaration
\*---------------------------------------------------------------------------*/

class picardLoop
:
    public loop
{

protected:

    // Protected data

        //- Picard iteration stops when max inter-solver residual drops below this
        scalar maxResidual_;

        //- Hard cap on Picard iterations per time-step
        label maxIterations_;

        //- Coupling is skipped (solvers run independently) before this simulation time
        scalar couplingStartTime_;


private:

    // Private Member Functions

        //- Disallow default bitwise copy construct
        picardLoop(const picardLoop&);

        //- Disallow default bitwise assignment
        void operator=(const picardLoop&);


public:

    //- Runtime type information
    TypeName("picardLoop")


    // Constructors

        //- Construct from loop name and run time (no mesh required)
        picardLoop(const word& name, const Time& runTime);


    //- Destructor
    virtual ~picardLoop() {}


    // Member Functions

        //- Read convergence parameters from the loop's dict entry
        virtual void readConfig(const dictionary& loopDict);

        //- Run one time-step: Picard iteration over all children until convergence
        virtual void correctPhysics();
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace solvers
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
