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
    Foam::logicBlock

Description
    Abstract base class for run-time selectable region logicBlocks.

SourceFiles
    logicBlock.C
    logicBlockNew.C

\*---------------------------------------------------------------------------*/

#ifndef logicBlock_H
#define logicBlock_H

#include "dynamicFvMesh.H"
#include "argList.H"
#include "volFields.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                        Class logicBlock Declaration
\*---------------------------------------------------------------------------*/

class logicBlock
:
    public regIOobject
{
private:

    // Private Member Data


    // Private Member Functions

        //- Dummy write for regIOobject
        virtual bool writeData(Ostream&) const;


protected:

    // Protected Data

        //- Region mesh
        dynamicFvMesh& mesh_;

        //- Time
        const Time& runTime_;

        //- Logic block dictionnary
        const dictionary& dict_;

        //- Dictionary from which time dependent variable are read
        IOdictionary& controllerState_;

        //- Name of the logic block
        word name_;

        //- Input type ("uniform", "cellZone")
        word inputRegionType_;

        //- List of input types ("uniform", "cellZone")
        wordList inputRegionTypes_;

        //- Name of input field
        word inputField_;

        //- Names of input field
        wordList inputFields_;

        //-
        labelList inputCellZone_;

        //-
        List<labelList> inputCellZones_;

        //-
        word outputRegionType_;

        //- Name of output field
        word outputField_;

        //-
        scalar outputValue_;

        //-
        labelList outputCellZone_;

        //- Choose between SISO and MISO
        bool isMultipleInputs_;

public:


    //- Runtime type information
    TypeName("logicBlock");


    // Declare run-time constructor selection table

        declareRunTimeSelectionTable
        (
            autoPtr,
            logicBlock,
            dictionary,
            (
                dynamicFvMesh& mesh,
                const dictionary& dict,
                IOdictionary& controllerState
            ),
            (mesh, dict, controllerState)
        );


    // Constructors

        //- Construct from region mesh
        logicBlock
        (
            dynamicFvMesh& mesh,
            const dictionary& dict,
            IOdictionary& controllerState
        );

        //- Disallow default bitwise copy construction
        logicBlock(const logicBlock&) = delete;


    // Selectors

        //- Select, construct and return the logicBlock
        static autoPtr<logicBlock> New
        (
            const word& logicBlockName,
            dynamicFvMesh& mesh,
            const dictionary& dict,
            IOdictionary& controllerState
        );

        //- Load the specified logicBlock library
        static void load(const word& logicBlockName);


    //- Destructor
    virtual ~logicBlock();


    // Member Functions

        //- Advance
        virtual void correct() = 0;

        //-
        void writeOutputValue();


    // Access Functions

        //-
        virtual scalar getResidual()=0;

        //-
        virtual scalar maxDeltaT()=0;

        //-
        bool getIsMultipleInputs() const
        {
            return isMultipleInputs_;
        }

        //- Name of input
        word getInputField() const
        {
            return inputField_;
        }

        //- Names of input
        wordList getInputFields() const
        {
            return inputFields_;
        }

        //-
        scalar getInputValue() const;

        //-
        scalarList getInputValues() const;

        //- Name of output
        word getOutputField() const
        {
            return outputField_;
        }

        //- Output value
        scalar getOutputValue() const
        {
            return outputValue_;
        }

        //- Name of region
        word regionName()
        {
            return mesh_.name();
        }

        //- Ref to runTime
        inline virtual const Time& runTime()
        {
            return runTime_;
        }

        //- Ref to mesh
        inline virtual const fvMesh& mesh()
        {
            return mesh_;
        }


    // Member Operators

        //- Disallow default bitwise assignment
        void operator=(const logicBlock&) = delete;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
