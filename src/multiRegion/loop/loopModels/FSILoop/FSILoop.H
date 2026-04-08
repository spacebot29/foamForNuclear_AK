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
    Foam::FSILoop

Description
    This class implements a dedicated Fluid–Structure Interaction (FSI) solver
    that couples a single fluid region to a single solid region using the
    Arbitrary Lagrangian–Eulerian (ALE) approach. The solver is designed as a
    specialized loop that advances both physics in a tightly coupled manner
    within each time step, ensuring consistent interface conditions for velocity,
    displacement, and traction. It assumkes that the solid and fluid are coupled
    through a single patch on both sides, allowing for a direct exchange of
    information between the fluid and solid regions. The fluid solver is expected
    to support dynamicFvMesh in order to deform the mesh according to the solid
    displacement. The loop assumes that the solid region is not deformed, using
    a non-updated approach for the displacement solution.

\par Options

    \table
        Property        | Description               | Req'd | Default value
        subSolvers      | List of subsolvers        | yes   |
        maxIterations   | Maximum number of iterations | yes |
        maxResidual     | Maximum residual          | yes |
        FSILoopCoeffs   | Sub-dict for FSI          | yes |
        fluidRegionName | Name of the fluid region  | yes |
        solidRegionName | Name of the solid region  | yes |
        solidSidePatchName | Name of the coupled patch on the solid side | yes |
        fluidSidePatchName | Name of the coupled patch on the fluid side | yes |
        underRelaxationFactor | Under-relaxation factor for the coupling | yes |
        couplingStartTime | Time after which the coupling starts | no | 0
        thermalCoupling |                           | no | false
    \endtable

Usage
    In regionsDict, a subDict in regionsDict/regionSolvers is used to create a FSILoop

    \verbatim
        regionSolvers
        {
            Level_1
            {
                subSolvers
                {
                    fluid rhoPimpleFoam;
                    solid thermoMechanics;
                    ...
                    arbitraryName  solverName;
                }

                maxIterations 100;
                maxResidual 1e-5;

                FSILoopCoeffs
                {
                    fluidRegionName     fluid; // Name of the fluid region
                    solidRegionName     solid; // Name of the solid region
                    solidSidePatchName  plate; // Name of the coupled patch on the solid side
                    fluidSidePatchName  plate; // Name of the coupled patch on the fluid side
                    underRelaxationFactor 0.05; // Under-relaxation factor for the coupling
                    couplingStartTime   2; // Time after which the coupling starts
                }
            }
        }
    \endverbatim

SourceFiles
    FSILoop.C

\*---------------------------------------------------------------------------*/

#ifndef FSILoop_H
#define FSILoop_H

#include "loop.H"
#include "volPointInterpolation.H"
#include "addToRunTimeSelectionTable.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace solvers
{

/*---------------------------------------------------------------------------*\
                          Class FSILoop Declaration
\*---------------------------------------------------------------------------*/

class FSILoop
:
    public loop
{
protected:

    // Protected data

        //- Full regionSolvers sub-dictionary for this loop, read from regionsDict
        dictionary multiPhysicsDict_;

        //- FSILoopCoeffs sub-dictionary
        dictionary FSIProperties_;

        //- Names of the fluid and solid regions as specified in regionsDict
        word fluidRegionName_;
        word solidRegionName_;

        //- Patch index on the fluid side of the FSI interface (single patch only)
        label fluidPatchID_;

        //- Patch index on the solid side of the FSI interface (single patch only)
        label solidPatchID_;

        //- Indices into solvers_ for quick access to fluid and solid solvers
        label fluidSolverID_;
        label solidSolverID_;

        //- Under-relaxation factor applied to solid displacement before mesh motion
        scalar underRelaxation_;

        //- Coupling is skipped before this simulation time
        scalar couplingStartTime_;

        //- Picard iteration stops when interface displacement residual drops below this
        scalar maxResidual_;

        //- Hard cap on Picard iterations per time-step
        label maxIterations_;

        //- If true, temperature and heat flux are also exchanged at the interface
        bool thermalCoupling_;

        //- Vol-to-point interpolator for the solid displacement field (needed for ALE mesh motion)
        autoPtr<volPointInterpolation> solidInterpolator_;

        //- Solid face-centre displacements from the previous Picard iteration (for residual computation)
        autoPtr<vectorField> oldDisplacementAtFaces_;

        //- Solid displacement field interpolated onto the fluid patch (ALE motion source)
        autoPtr<volVectorField> fluidDisplacementAtSolid_;


private:

    // Private Member Functions

        //- Disallow default bitwise copy construct
        FSILoop(const FSILoop&);

        //- Disallow default bitwise assignment
        void operator=(const FSILoop&);


public:

    //- Runtime type information
    TypeName("FSILoop")


    // Constructors

        //- Construct from loop name and run time (no mesh required)
        FSILoop(const word& name, const Time& runTime);

    // Selectors


    //- Destructor
    	virtual ~FSILoop(){}


    // Member Functions

        //- Read FSI-specific configuration and set up ALE interpolators
        virtual void readConfig(const dictionary& loopDict);

        //- Run one time-step: Picard iteration exchanging displacement and traction at the interface
        virtual void correctPhysics();

        //- Deform the fluid mesh using the (relaxed) solid displacement and update mesh motion BCs
        void fromSolidToFluid();

        //- Map fluid traction (pressure + viscous stress) onto the solid patch BCs
        void fromFluidToSolid();

        //- Return the L2 norm of interface displacement change (convergence residual)
        scalar calcFSIResidual();

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
} // End namespace Foam
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
