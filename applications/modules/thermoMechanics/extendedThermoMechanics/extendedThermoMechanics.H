/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2011 OpenFOAM Foundation
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Class
    Foam::extendedThermoMechanics

Description


SourceFiles
    extendedThermoMechanics.C

\*---------------------------------------------------------------------------*/

#ifndef extendedThermoMechanics_H
#define extendedThermoMechanics_H

// Include standard classes
#include "fvCFD.H"
#include "SortableList.H"

#include "globalOptions.H"
#include "fieldWriteSelection.H"
#include "offbeatTime.H"
#include "thermalSubSolver.H"
#include "mechanicsSubSolver.H"
#include "gapGasModel.H"
#include "fissionGasRelease.H"
#include "burnup.H"
#include "neutronicsSubSolver.H"
#include "heatSource.H"
#include "fastFlux.H"
#include "sliceMapper.H"
#include "materials.H"
#include "rheology.H"
#include "corrosion.H"
#include "elementTransport.H"


#ifdef OPENFOAMFOUNDATION
#include "flowSubSolver.H"
#include "helperFuns.H"
#endif

#include "InterpolateTables.H"
#include "solver.H"

#include "runTimeSelectionTables.H"
#include "dynamicFvMesh.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
// FMU control of a standalone OFFBEAT run (FMU4FOAM, built with --fmi)
class fmuControl;
}

namespace Foam
{
namespace solvers
{


/*---------------------------------------------------------------------------*\
                         Class extendedThermoMechanics Declaration
\*---------------------------------------------------------------------------*/

class extendedThermoMechanics
:
    public solver
{
    // Private function
    
        //- Static function to read input dict with correct name
        static IOdictionary readInputDict(const fvMesh& mesh);

    // Private data

        //- Time of the mesh: a plain Time under GeN-Foam, never cast to
        //  offbeatTime (the user time comes from Time::timeToUserTime)
        const Time& runTime_;

        //- Main dictionary
        IOdictionary solverDict_;
        
        //- Global options (e.g. pin direction)
        globalOptions globalOpt_;

        //- Materials
        autoPtr<materials> mat_;

        //- Slice mapper
        autoPtr<sliceMapper> mapper_;

        //- Rheology
        autoPtr<rheology> rheo_;

        //- Heat source
        autoPtr<heatSource> heatSrc_;

        //- Burnup and depletion
        autoPtr<burnup> burnup_;

        //- Neutronics solver
        autoPtr<neutronicsSubSolver> neutronics_;

        //- Fast flux
        autoPtr<fastFlux> fastFlux_;

        //- Thermal solver
        autoPtr<thermalSubSolver> thermal_;

        //- Mechanics solver
        autoPtr<mechanicsSubSolver> mechanics_;

        //- Fission gas release
        autoPtr<fissionGasRelease> fgr_;

        //- Gap gas model
        autoPtr<gapGasModel> gapGas_;

        //- Corrosion model
        autoPtr<corrosion> corrosion_;

        //- Element transport solvers
        autoPtr<elementTransport> elementTransport_;

#ifdef OPENFOAMFOUNDATION
        //- Flow Solver
        autoPtr<flowSubSolver> flow_;
#endif

        //- Number of Outer iterations (reset at each time steo)
        scalar nOuterIter_;

        //- Total number of iterations from start to finish
        scalar totalIterations_;

        //- Largest initial residual of the temperature solves of the last
        //  call (correctPhysics or correctTightlyCoupledPhysics) that
        //  OFFBEAT's convergence check did not accept; zero if it accepted
        //  them all
        scalar thermalResidual_;

        //- The same for the mechanics solves (largest component); zero if
        //  the call did not solve the mechanics
        scalar mechanicsResidual_;

        //- Fields written by the region: all of them, unless the entry
        //  writeFields of solverDict_ selects some
        fieldWriteSelection writeSelection_;

    // Private Member Functions

        //- Disallow default bitwise copy construct
        extendedThermoMechanics(const extendedThermoMechanics&);

        //- Disallow default bitwise assignment
        void operator=(const extendedThermoMechanics&);

public:

    TypeName("extendedThermoMechanics");

    // Constructors

        //- Construct from mesh, materials and dictionary
        extendedThermoMechanics
        (
            dynamicFvMesh& mesh
        );

    // Selectors

        //- Destructor
        virtual ~extendedThermoMechanics()
        {}

    // Member Functions

        //- Run extendedThermoMechanics
        virtual void correctPhysics();

        //- As correctPhysics, exchanging with the FMU of a standalone OFFBEAT
        //  run when solveFMI is true in controlDict (the FMU is not used in a
        //  build without FMU4FOAM)
        void correctPhysics(fmuControl* fmu);

        //- Physics without the mechanics solve
        virtual void correctTightlyCoupledPhysics();

        //- Shared implementation of the entry points above; fmu is nullptr
        //  except in a standalone run
        void correctPhysicsImpl(const bool includeMechanics, fmuControl* fmu);

        //- Return next deltaT according to adjustable time class
        virtual scalar maxDeltaT();

        //- Return end time
        virtual scalar endTime();

    // Access Functions
        
        //- Return total number of iterations
        virtual scalar totalIterations()
        {
            return totalIterations_;
        }
        
        //- Return current number of outer iterations
        virtual scalar nOuterIter()
        {
            return nOuterIter_;
        }

        //- Residual of the last call for the region loops: the largest
        //  initial residual of its temperature and mechanics solves that
        //  OFFBEAT's convergence check did not accept, zero if converged
        virtual scalar getResidual()
        {
            return max(thermalResidual_, mechanicsResidual_);
        }

        //- Thermal residual of the last call for the region loops: the same
        //  for the temperature solves only
        virtual scalar getThermalResidual()
        {
            return thermalResidual_;
        }

        //- No mesh motion from system/regionsDict: OFFBEAT moves the mesh of
        //  its region itself in its updated-Lagrangian modes, so a
        //  meshDeformation entry for the region is ignored (as fuelBehaviour)
        virtual void deformMesh()
        {}

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
} //End namespace solvers
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
