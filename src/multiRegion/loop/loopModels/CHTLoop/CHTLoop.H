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
    Foam::CHTLoop

Description
    This class implements a loop for the conjugate heat transfer (CHT) problems.
    It is designed to handle the coupling between fluid and solid regions in a
    multi-region simulation. It iteratively solves the energy equations for both
    fluid and solid regions, allowing for the exchange of thermal information
    between them, in particular assuring temperature and heat flux continuity.

\par Options

    \table
        Property        | Description               | Req'd | Default value
        subSolvers      | List of subsolvers        | yes   |
        maxIterations   | Maximum number of iterations | yes |
        maxResidual     | Interface RMS temperature error [K] at which the loop stops | yes |
        CHTLoopCoeffs   | Sub-dict for CHT          | yes |
        fluidRegionName | Name of the fluid region  | yes |
        solidRegionName | Name of the solid region  | yes |
        solidPatches    | Name of the coupled patch on the solid side | yes |
        fluidPatches    | Name of the coupled patch on the fluid side | yes |
        couplingStartTime | Time after which the coupling starts | no | 0
        useHTC          |                           | no | false
        oneWayCoupling  |                           | no | false
        solidKappa      |                           | no | k
        fluidKappa      |                           | no | kappaEff
        includeFluidMechanicsInLoop | Solve fluid momentum and pressure on every coupling iteration | no | true
        deferMechanics  | Solve the solid mechanics once, after the loop converges (ignored if the mechanics warps the mesh) | no | false
    \endtable

Usage
    In regionsDict, the CHTLoops subDict is used to create a
    CHTLoop

    \verbatim
        regionSolvers
        {
            Level_0
            {
                CHTLoop1    CHTLoop;
            }
            CHTLoop1
            {
                solvers // list of solvers
                {
                    regionName      solverName;
                    fluidRegion     onePhase;
                    neutroRegion    diffusionNeutronics;
                    CHTLoop2        CHTLoop;
                }
                maxResidual 0.01;      // interface RMS temperature error [K]
                maxIterations 3;       // maximum number of iterations before the loop is ended
                includeFluidMechanicsInLoop  false; // defaulted to true
                deferMechanics               true;  // defaulted to false
            }
            CHTLoop2
            {
                ...
            }
        }
    \endverbatim

    includeFluidMechanicsInLoop false: fluid momentum and pressure only on the first
    coupling iteration. deferMechanics true: solid mechanics once, after the loop
    converges (ignored if the mechanics warps the mesh).

SourceFiles
    CHTLoop.C

\mainauthor Author of this file (and associated .C or included .H files):
    Giovanni Nervi <giovanni.nervi@epfl.ch>, EPFL (Switzerland)

\*---------------------------------------------------------------------------*/

#ifndef CHTLoop_H
#define CHTLoop_H

#include "volFields.H"
#include "fvCFD.H"
#include "meshHandler.H"
#include "dynamicFvMesh.H"
#include "volPointInterpolation.H"
#include "solver.H"
#include "loop.H"
#include "addToRunTimeSelectionTable.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace solvers
{

/*---------------------------------------------------------------------------*\
                          Class CHTLoop Declaration
\*---------------------------------------------------------------------------*/

class CHTLoop
:
    public loop
{
protected:

    // Protected data

        //-
        dictionary multiPhysicsDict_;

        //-
        dictionary CHTProperties_;

        word fluidRegionName_;
        word solidRegionName_;
        label fluidSolverID_;
        label solidSolverID_;

        //- List of coupled patches
        labelList fluidPatchIDs_;
        labelList solidPatchIDs_;

        scalar couplingStartTime_;
        scalar maxResidual_;
        label maxIterations_;
        bool useHTC_;
        bool oneWayCoupling_;

        //- Solve fluid momentum and pressure on every coupling iteration
        bool includeFluidMechanicsInLoop_;

        //- Solve the solid mechanics after the loop converges
        bool deferMechanics_;
        word fluidKappa_;
        word solidKappa_;


private:

    // Private Member Functions

        //- Disallow default bitwise copy construct
        CHTLoop(const CHTLoop&);

        //- Disallow default bitwise assignment
        void operator=(const CHTLoop&);


public:

    //- Runtime type information
    TypeName("CHTLoop")


    // Constructors

        //- Construct from mesh
        CHTLoop(dynamicFvMesh& mesh);

    // Selectors


    //- Destructor
    	virtual ~CHTLoop(){}


    // Member Functions

        //- Access
        virtual void createSolvers(word name);

        //-
        virtual void correctPhysics();

        //-
        void fromSolidToFluid();

        //-
        void fromFluidToSolid();

        //- Interface RMS temperature mismatch [K], max over coupled patches
        scalar calcCHTResidual();

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
} // End namespace Foam
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
