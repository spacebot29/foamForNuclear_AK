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
    Foam::solvers::loop

Description
    Abstract base class for multi-physics tight-coupling loops.

    A loop orchestrates an ordered set of physicsBlocks (solvers or nested
    loops) and iterates over them using a Picard scheme until convergence.
    Unlike solver, a loop owns no region mesh — it is a pure orchestrator.

    Concrete loop types (picardLoop, CHTLoop, FSILoop, ...) derive from this
    class and implement correctPhysics() with their specific coupling strategy.

    The execution tree can be arbitrarily nested: a loop's children may
    themselves be loops, enabling hierarchical multi-scale coupling.

Usage
    In system/regionsDict, define the execution tree under the "execution"
    block.  Loops are expressed as named sub-dictionaries:

    \verbatim
    regions
    {
        fluidRegion     onePhase;
        neutroRegion    diffusionNeutronics;
        solidRegion     thermoMechanics;
    }

    execution
    {
        neutroTM                        // loop name
        {
            type          picardLoop;
            maxResidual   1e-5;
            maxIterations 10;
            sequence
            {
                neutroRegion;           // leaf solver
                solidRegion;            // leaf solver
            }
        }
        fluidRegion;                    // leaf solver, solved loosely
    }
    \endverbatim

SourceFiles
    loop.C

\*---------------------------------------------------------------------------*/

#ifndef loop_H
#define loop_H

#include "physicsBlock.H"
#include "IOdictionary.H"
#include "UPtrList.H"
#include "meshHandler.H"
#include "runTimeSelectionTables.H"
#include "Time.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

namespace solvers
{

/*---------------------------------------------------------------------------*\
                          Class loop Declaration
\*---------------------------------------------------------------------------*/

class loop
:
    public physicsBlock,
    public IOdictionary
{

protected:

    // Protected data

        //- Name of this loop as it appears in the execution tree
        word loopName_;

        //- Reference to run time (used for dict I/O and mapTheseFields calls)
        const Time& runTime_;

        //- Non-owning ordered list of child physicsBlocks for this loop
        //  Ownership of solvers lives in regionSolvers; ownership of nested
        //  loops lives in regionSolvers::allLoops_
        UPtrList<physicsBlock> children_;

        //- Names of all children in execution order
        wordList childNames_;

        //- Names of children that are plain solvers (not loops), used for mapTheseFields
        wordList singlePhysicsChildNames_;

        //- Non-owning pointer to the global mesh/field mapper, set via setMapper()
        meshHandler* meshHandler_;


private:

    // Private Member Functions

        //- Disallow default bitwise copy construct
        loop(const loop&);

        //- Disallow default bitwise assignment
        void operator=(const loop&);


public:

    //- Runtime type information
    TypeName("loop")

    // Declare run-time constructor selection table (keyed on Time, not mesh)
    declareRunTimeSelectionTable
    (
        autoPtr,
        loop,
        Time,
        (const word& name, const Time& runTime),
        (name, runTime)
    );


    // Constructors

        //- Construct from loop name and run time (no mesh required)
        loop(const word& name, const Time& runTime);


    // Selectors

        //- Create and return a loop of the given type
        static autoPtr<loop> New
        (
            const word& loopType,
            const word& loopName,
            const Time& runTime
        );


    //- Destructor
    virtual ~loop() {}


    // Member Functions

        //- Needed to satisfy IOdictionary pure virtual
        virtual bool writeData(Ostream& os) const
        {
            return os.good();
        }

        //- Name of this loop (satisfies physicsBlock::blockName())
        virtual word blockName() const
        {
            return loopName_;
        }

        //- Store a reference to the global meshHandler for field mapping during iterations
        void setMapper(meshHandler& mapper)
        {
            meshHandler_ = &mapper;
        }

        //- Set the ordered list of child physicsBlocks and their names
        void setChildren
        (
            UPtrList<physicsBlock>& children,
            const wordList& childNames,
            const wordList& singlePhysicsChildNames
        );

        //- Read loop-specific configuration and convergence parameters
        virtual void readConfig(const dictionary& loopDict) = 0;

        //- Run one time-step: Picard iteration over children until convergence
        //  Satisfies physicsBlock::execute()
        virtual void execute()
        {
            correctPhysics();
        }

        //- Initialize baffle-less mesh fields on all children
        virtual void correctBaffleLessFields();

        //- Core Picard iteration logic — implemented by each concrete loop type
        virtual void correctPhysics() = 0;

        //- Maximum stable time-step: minimum over all children
        virtual scalar maxDeltaT();

        //- Convergence residual: maximum over all children
        virtual scalar getResidual();
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace solvers
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
