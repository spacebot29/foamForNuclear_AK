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
        maxResidual     | Maximum residual          | yes |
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
        includeFluidMechanicsInLoop |               | no | ()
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
                maxResidual 0.00005;   // residual after which the iteration is ended
                maxIterations 3;       // maximum number of iterations before the loop is ended
                includeFluidMechanicsInLoop  false; //defaulted to false
            }
            CHTLoop2
            {
                ...
            }
        }
    \endverbatim

    If includeFluidMechanicsInLoop entry is set to false (default value), for the thermal-hydraulics
    solvers only the energy is solved iteratively with the other physics, while the fluid-mechanics
    is solved only once at the beginning of the iteration. This is done so that useless
    fluid-mechanics iterations are solved.

SourceFiles
    CHTLoop.C

\mainauthor Author of this file (and associated .C or included .H files):
    Giovanni Nervi <giovanni.nervi@epfl.ch>, EPFL (Switzerland)

\*---------------------------------------------------------------------------*/

#ifndef CHTLoop_H
#define CHTLoop_H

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

        //- Full regionSolvers sub-dictionary for this loop, read from regionsDict
        dictionary multiPhysicsDict_;

        //- CHTLoopCoeffs sub-dictionary
        dictionary CHTProperties_;

        //- Names of the fluid and solid regions as specified in regionsDict
        word fluidRegionName_;
        word solidRegionName_;

        //- Indices into solvers_ for quick access to fluid and solid solvers
        label fluidSolverID_;
        label solidSolverID_;

        //- Patch indices on the fluid side of the coupled interface (ordered, matches solidPatchIDs_)
        labelList fluidPatchIDs_;

        //- Patch indices on the solid side of the coupled interface (ordered, matches fluidPatchIDs_)
        labelList solidPatchIDs_;

        //- Coupling is skipped before this simulation time
        scalar couplingStartTime_;

        //- Picard iteration stops when interface temperature residual drops below this
        scalar maxResidual_;

        //- Hard cap on Picard iterations per time-step
        label maxIterations_;

        //- If true, exchange heat via a heat transfer coefficient rather than direct temperature mapping
        bool useHTC_;

        //- If true, only the first region drives the second (no feedback loop)
        bool oneWayCoupling_;

        //- Name of the effective thermal conductivity field on the fluid side
        word fluidKappa_;

        //- Name of the thermal conductivity field on the solid side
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

        //- Construct from loop name and run time (no mesh required)
        CHTLoop(const word& name, const Time& runTime);

    // Selectors


    //- Destructor
    	virtual ~CHTLoop(){}


    // Member Functions

        //- Read CHT-specific configuration (regions, patches, convergence params)
        virtual void readConfig(const dictionary& loopDict);

        //- Run one time-step: Picard iteration exchanging T and heat flux at the interface
        virtual void correctPhysics();

        //- Map solid interface temperature and heat flux onto the fluid patch BCs
        void fromSolidToFluid();

        //- Map fluid interface temperature and heat flux onto the solid patch BCs
        void fromFluidToSolid();

        //- Return the L2 norm of interface temperature difference (convergence residual)
        scalar calcFSIResidual();

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
} // End namespace Foam
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
