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
    Foam::regionSolvers

Description
    Top-level manager for the GeN-Foam multi-region framework.

    Reads system/regionsDict and builds the complete execution tree:

    - The "regions" block maps region names to solver types; all solver
      objects are created here and owned by this class.
    - The "execution" block defines the top-level execution order.
      Plain region names are solved loosely (once per time-step); named
      sub-dictionaries create coupling loops (picardLoop, CHTLoop, ...) that
      iterate their children tightly until convergence.

    The main time loop simply calls execute() on each top-level physicsBlock:

    \verbatim
    forAll(solvers, i)
        solvers[i].execute();
    \endverbatim

    Example system/regionsDict:

    \verbatim
    regions
    {
        fluidRegion   onePhase;
        neutroRegion  diffusionNeutronics;
        solidRegion   thermoMechanics;
    }

    execution
    {
        fluidRegion;                    // loose — solved once per time-step

        neutroTM                        // tight — Picard loop
        {
            type          picardLoop;
            maxResidual   1e-5;
            maxIterations 10;
            sequence
            {
                neutroRegion;
                solidRegion;
            }
        }
    }

    mappings { ... }
    \endverbatim

SourceFiles
    regionSolvers.C

\*---------------------------------------------------------------------------*/

#ifndef regionSolvers_H
#define regionSolvers_H

#include "physicsBlock.H"
#include "solver.H"
#include "loop.H"
#include "meshHandler.H"
#include "UPtrList.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                      Class regionSolvers Declaration
\*---------------------------------------------------------------------------*/

class regionSolvers
{
    // Private Member Data

        //- Owns all region meshes and the mesh-to-mesh field mappers
        meshHandler meshHandler_;

        //- Owns all physics solver objects (created from the "regions" block)
        PtrList<solver> solvers_;

        //- Owns all loop objects at every nesting level (created from "execution")
        PtrList<solvers::loop> allLoops_;

        //- Non-owning ordered refs to the top-level physicsBlocks for the main loop
        UPtrList<physicsBlock> topLevel_;

        //- Info prefix used for global (non-region-specific) messages
        string prefix0_;

        //- Per-block Info prefixes (padded block names), set before each execute() call
        stringList prefixes_;

        //- Inverse RBF interpolation matrix, used for radial-basis-function field mapping
        SquareMatrix<scalar> invRBFmatrix_;


    // Private Member Functions

        //- Recursively build the execution tree from a sequence dict entry.
        //  Leaf words look up a solver from solverMap.
        //  Dict entries create a loop, store it in allLoops_, wire children,
        //  and add it to the target list.
        void buildExecutionLevel
        (
            const dictionary& seqDict,
            const Time& runTime,
            UPtrList<physicsBlock>& target,
            wordList& names,
            wordList& singlePhysicsNames
        );


public:

    // Constructors

        //- Construct from run time; reads system/regionsDict
        regionSolvers(const Time& runTime);

        //- Disallow default bitwise copy construction
        regionSolvers(const regionSolvers&) = delete;


    //- Destructor
    ~regionSolvers();


    // Member Functions

        //- Return the number of top-level physicsBlocks
        inline label size() const;

        //- Set the Info prefix to space padding for global messages
        void setGlobalPrefix() const;

        //- Set the Info prefix to the space padded block name at index i
        void setPrefix(const label i) const;

        //- Reset the Info prefix to null
        void resetPrefix() const;

        //- Access the global mesh/field mapper
        meshHandler& mapper()
        {
            return meshHandler_;
        }


    // Iterator — loops over topLevel_, setting the Info prefix for each entry

        class iterator;
        friend class iterator;

        class iterator
        {
            regionSolvers& rs_;
            label index_;

        public:

            friend class regionSolvers;

            inline explicit iterator(regionSolvers&);

            inline bool operator==(const iterator&) const;
            inline bool operator!=(const iterator&) const;

            inline physicsBlock& operator*();
            inline physicsBlock& operator()();
            inline physicsBlock* operator->() const;

            inline iterator operator++();
            inline iterator operator++(int);
        };

        //- Return an iterator to begin traversing the top-level blocks
        inline iterator begin();

        //- Return an iterator to end traversing the top-level blocks
        inline iterator end();


    // Member Operators

        //- Set the prefix for block i and return the corresponding physicsBlock
        physicsBlock& operator[](const label i);

        //- Disallow default bitwise assignment
        void operator=(const regionSolvers&) = delete;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#include "regionSolversI.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
