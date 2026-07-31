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
    Foam::controllerModel

Group
    none

Description
    Base class for controllerModel models.

Usage

    In the controllerModelProperties file
    \verbatim
        rrr        true;
    \endverbatim


\mainauthor of this file (and associated .C or included .H files):
    Thomas Guilbaud

SourceFiles
    controllerModel.C


\*---------------------------------------------------------------------------*/

#ifndef controllerModel_H
#define controllerModel_H

#include "volFields.H"
#include "rhoThermo.H"
#include "fvMatrices.H"
#include "autoPtr.H"
#include "runTimeSelectionTables.H"
#include "coordinateSystem.H"
#include "fvCFD.H"
#include "turbulentFluidThermoModel.H"
#include "volPointInterpolation.H"
#include "meshToMesh.H"
#include "solver.H"
#include "timeProfile.H"
#include "dynamicFvMesh.H"
#include "logicBlock.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

namespace solvers
{
/*---------------------------------------------------------------------------*\
                          Class controllerModel Declaration
\*---------------------------------------------------------------------------*/

class controllerModel
:
    public solver,
    public IOdictionary
{

protected:

    //- Dictionary from which time dependent variable are read
    IOdictionary controllerState_;

    //- Target power
    // scalar pTarget_;

    //- Old total power
    // scalar pTotOld_;

    //- List of logic blocks
    PtrList<logicBlock> logicBlocks_;

    //- Input fields
    PtrList<volScalarField> inputFields_;

    //- Output fields
    PtrList<volScalarField> outputFields_;

    //- Eigenvalue flag
    // bool eigenvaluecontrollerModel_;

    scalar residual_;


private:

    //- Disallow default bitwise copy construct
    controllerModel(const controllerModel&);

    //- Disallow default bitwise assignment
    void operator=(const controllerModel&);

public:

    //- Runtime type information
    TypeName("controllerModel")

    //- Constructors

        //- Construct from mesh
        controllerModel(dynamicFvMesh& mesh);

    //- Selectors

        //- Return a reference to the selected model
        // static autoPtr<controllerModel> New
        // (
        //     fvMesh& mesh,
        //     bool multiRegion = false
        // );

    //- Destructor
        virtual ~controllerModel(){}

    //- Member Functions

        //- Solve
        virtual void correctPhysics();

        virtual scalar maxDeltaT();

        virtual scalar getResidual()
        {
            return residual_;
        }

        virtual void correctBaffleLessFields();

        template<class Type>
        void correctBaffleLessField(word fieldName, fvMesh& baffleLessMesh);

        virtual void deformMesh()
        {};


        //- Required to remove "abstractedness" from IOdictionary
        virtual bool writeData(Ostream& os) const
        {
            return os.good();
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
} //End namespace solvers
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
