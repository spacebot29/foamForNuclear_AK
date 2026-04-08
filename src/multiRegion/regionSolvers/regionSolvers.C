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

#include "regionSolvers.H"
#include "Time.H"

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::regionSolvers::buildExecutionLevel
(
    const dictionary& seqDict,
    const Time& runTime,
    UPtrList<physicsBlock>& target,
    wordList& names,
    wordList& singlePhysicsNames
)
{
    const wordList seq(seqDict.get<wordList>("sequence"));

    forAll(seq, i)
    {
        const word& entryName = seq[i];

        if (seqDict.found(entryName))
        {
            // Loop node — create it, wire its children, then call readConfig
            const dictionary& loopDict = seqDict.subDict(entryName);
            const word loopType = loopDict.get<word>("type");

            Info<< "Creating loop " << entryName
                << " of type " << loopType << nl << endl;

            autoPtr<solvers::loop> loopPtr =
                solvers::loop::New(loopType, entryName, runTime);

            loopPtr->setMapper(meshHandler_);

            // Recursively build children — pass loopDict directly so nested
            // loop subDicts and the sequence list are both accessible
            UPtrList<physicsBlock> childBlocks;
            wordList childNames;
            wordList childSingleNames;
            buildExecutionLevel
            (
                loopDict,
                runTime,
                childBlocks,
                childNames,
                childSingleNames
            );

            loopPtr->setChildren(childBlocks, childNames, childSingleNames);
            loopPtr->readConfig(loopDict);

            // Store ownership in allLoops_, add non-owning ref to target
            allLoops_.append(loopPtr.ptr());
            target.append(&allLoops_[allLoops_.size()-1]);
            names.append(entryName);
            // loops are not "single physics" at this level
        }
        else
        {
            // Leaf solver node — find by name in the already-built solvers_ list
            solver* solverPtr = nullptr;
            forAll(solvers_, si)
            {
                if (solvers_[si].blockName() == entryName)
                {
                    solverPtr = &solvers_[si];
                    break;
                }
            }

            if (!solverPtr)
            {
                FatalErrorInFunction
                    << "Region '" << entryName
                    << "' listed in execution block not found in regions block"
                    << exit(FatalError);
            }

            Info<< "Adding region " << entryName
                << " to execution tree" << nl << endl;

            target.append(solverPtr);
            names.append(entryName);
            singlePhysicsNames.append(entryName);
        }
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::regionSolvers::regionSolvers(const Time& runTime)
:
    meshHandler_(runTime)
{
    IOdictionary regionsDict
    (
        IOobject
        (
            "regionsDict",
            runTime.system(),
            runTime.db(),
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );

    // ------------------------------------------------------------------ //
    // Step 1: Read "regions" block — create all solver objects
    // ------------------------------------------------------------------ //

    if (!regionsDict.found("regions"))
    {
        FatalIOErrorInFunction(regionsDict)
            << "'regions' block missing from regionsDict"
            << exit(FatalIOError);
    }

    const dictionary& regionsBlock = regionsDict.subDict("regions");

    forAllConstIter(dictionary, regionsBlock, iter)
    {
        const word regionName(iter().keyword());
        const word solverType(iter().stream());

        Info<< "Creating solver for region " << regionName
            << " (type: " << solverType << ")" << nl << endl;

        autoPtr<solver> s = solver::New(solverType, meshHandler_.returnMesh(regionName));
        solvers_.append(s.ptr());
    }

    // ------------------------------------------------------------------ //
    // Step 2: Read "execution" block — build the physicsBlock execution tree
    // ------------------------------------------------------------------ //

    if (!regionsDict.found("execution"))
    {
        FatalIOErrorInFunction(regionsDict)
            << "'execution' block missing from regionsDict"
            << exit(FatalIOError);
    }

    wordList topNames;
    wordList topSingleNames;
    buildExecutionLevel
    (
        regionsDict.subDict("execution"),
        runTime,
        topLevel_,
        topNames,
        topSingleNames
    );

    // ------------------------------------------------------------------ //
    // Step 3: Build padded Info prefixes for each top-level block
    // ------------------------------------------------------------------ //

    prefixes_.setSize(topLevel_.size());
    string::size_type maxLen = 0;

    forAll(topNames, i)
    {
        prefixes_[i] = topNames[i];
        maxLen = max(maxLen, topNames[i].size());
    }

    maxLen++;
    prefix0_.append(maxLen, ' ');

    forAll(prefixes_, i)
        prefixes_[i].append(maxLen - prefixes_[i].size(), ' ');

    // ------------------------------------------------------------------ //
    // Step 4: Create coupling fields in the mesh handler
    // ------------------------------------------------------------------ //

    meshHandler_.createCouplingFields(runTime);
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::regionSolvers::~regionSolvers()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::regionSolvers::setGlobalPrefix() const
{
    Pout.prefix() = prefix0_;
}


void Foam::regionSolvers::setPrefix(const label i) const
{
    Pout.prefix() = prefixes_[i];
}


void Foam::regionSolvers::resetPrefix() const
{
    Pout.prefix() = string::null;
}


// * * * * * * * * * * * * * * * Member Operators  * * * * * * * * * * * * * //

Foam::physicsBlock& Foam::regionSolvers::operator[](const label i)
{
    setPrefix(i);
    return topLevel_[i];
}


// ************************************************************************* //
