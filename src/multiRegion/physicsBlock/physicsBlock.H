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
    Foam::physicsBlock

Description
    Thin abstract base class for anything that can be stepped through time in
    the GeN-Foam multi-region framework.  Two concrete kinds of objects derive
    from this class:

      - solver  : owns a region mesh and solves a set of physics equations
      - loop    : owns no mesh, orchestrates a subset of physicsBlocks via
                  Picard iterations for tight coupling

    regionSolvers holds a PtrList<physicsBlock> (the execution tree top level)
    and the main time loop calls execute() on each entry without needing to
    know whether it is a plain solver or a coupling loop.

SourceFiles
    physicsBlock.C

\*---------------------------------------------------------------------------*/

#ifndef physicsBlock_H
#define physicsBlock_H

#include "scalar.H"
#include "word.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                       Class physicsBlock Declaration
\*---------------------------------------------------------------------------*/

class physicsBlock
{
public:

    //- Destructor
    virtual ~physicsBlock() {}


    // Member Functions

        //- Name identifying this block (region name for solvers, loop name for loops)
        virtual word blockName() const = 0;

        //- Execute one time-step: deform mesh, solve physics, update baffle-less fields
        virtual void execute() = 0;

        //- Initialize baffle-less mesh fields; called once before the time loop
        virtual void correctBaffleLessFields() {}

        //- Maximum stable time-step for this block
        virtual scalar maxDeltaT() = 0;

        //- Convergence residual used by coupling loops to assess inter-physics convergence
        virtual scalar getResidual() = 0;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
