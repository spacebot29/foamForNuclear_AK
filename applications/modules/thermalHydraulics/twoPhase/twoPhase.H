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
    Foam::solvers::twoPhase

Description
    This class encapsulates a two fluid + 1 stationary structure
    Eulerian solver.

    See the user guide, thermal-hydraulics module.

SourceFiles
    twoPhase.C

\mainauthor
    Stefan Radman (sradman@protonmail.com / stefan.radman@epfl.ch / )

\*---------------------------------------------------------------------------*/

#ifndef twoPhase_H
#define twoPhase_H

#include "thermalHydraulicsModel.H"
#include "twoPhaseDragFactor.H"
#include "myOps.H"
#include "upwind.H"
#include "gaussConvectionScheme.H"
#include "myMULES.H"
#include "dynamicFvMesh.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

namespace solvers
{

/*---------------------------------------------------------------------------*\
                      Class twoPhase Declaration
\*---------------------------------------------------------------------------*/

class twoPhase
:
    public thermalHydraulicsModel
{
public:

    enum class alphaEqnsSolver
    {
        MULES,
        implicitUpwind
    };

    static const Enum<alphaEqnsSolver> alphaEqnsSolverNames_;

    enum class partialEliminationMode
    {
        none,
        legacy,
        implicit
    };

    static const Enum<partialEliminationMode> partialEliminationModeNames_;

    enum class contErrCompensationMode
    {
        none,
        Su,
        Sp,
        SuSp
    };

    static const Enum<contErrCompensationMode> contErrCompensationModeNames_;

    enum class heStabilizationMode
    {
        cutoff,
        source
    };

    static const Enum<heStabilizationMode> heStabilizationModeNames_;



private:

    //- Phases

        //- Structure
        structure structure_;

        //- Fluids
        fluid fluid1_;
        fluid fluid2_;

        //- Total fluid phase fraction
        volScalarField movingAlpha_;

    //- Phase pairs

        //- Fluid1 - fluid2
        FFPair FFPair_;

        //- Fluid1 - structure
        FSPair F1SPair_;

        //- Fluid2 - structure
        FSPair F2SPair_;

    //- Two-phase friction multiplier model (optional, built only if
    //  physicsModels.twoPhaseDragMultiplierModel is given and not empty)
        autoPtr<twoPhaseDragFactor> twoPhaseDragFactorPtr_;

    //- Mixture quantities

        //- Mixture velocity
        volVectorField U_;

        //- Mixture density
        volScalarField rho_;

        scalar residual_;
        scalar energyResidual_;

    //- Miscellanea

    //- Global flags for time/subCycle control

        //- True if both fluids are present in the domain. Used to choose
        //  maxCoTwoPhase in maxDeltaT and the number of alpha sub-cycles
        //  with adjustSubCycles
        bool bothPhasesArePresent_;

        //- Initialised to false and not used: maxDeltaT tests the margin
        //  to phase change (marginToPhaseChange) directly
        bool withinMarginToPhaseChange_;

    //- Solution control

        //- Solver of the phase-fraction equations (MULES, implicitUpwind)
        const alphaEqnsSolver alphaEqnsSolver_;

        //- partialElimination mode
        const partialEliminationMode partialEliminationMode_;

        //- contErrCompensation mode
        const contErrCompensationMode UContErrCompensationMode_;
        const contErrCompensationMode heContErrCompensationMode_;

        //- Enthalpy stabilization mode for vanishing phases (cutoff, source)
        const heStabilizationMode heStabilizationMode_;

        //- Lower limit of the energy of both fluids in every cell with
        //  enthalpyStabilizationMode cutoff (PIMPLE entry enthalpyCutoff,
        //  J/kg, default 100)
        const scalar heCutoff_;

        //- PIMPLE entry oscillationLimiterFraction (default 0). It is read
        //  but not used anywhere in the solver. The blending of the
        //  face-momentum velocity reconstruction with a moving phase
        //  fraction-adjusted reconstruction that it describes is done by
        //  porousInterfaceSharpness (thermalHydraulicsModel, used in
        //  reconstructU_2p.H)
        const scalar oscillationLimiterFraction_;

public:

    TypeName("twoPhase");

    //- Constructors

        twoPhase
        (
            dynamicFvMesh& mesh
        );

        //- Destructor
        virtual ~twoPhase(){}

    //- Member Functions

        //- Solve thermal-hydraulics
        virtual void correctPhysics();
        virtual void correctTightlyCoupledPhysics();

        virtual scalar maxDeltaT() ;

        virtual scalar getResidual()
        {
            return residual_;
        };

        virtual scalar getThermalResidual()
        {
            return energyResidual_;
        }

        //- Correct fluid and structure temperatures without
        //  updating the flow regime map
        virtual void correctEnergy();

        //- Correct pressure, velocities without updating
        //  the flow regime map
        virtual void correctFluidMechanics();

        //- Correct models and coupling fields
        virtual void correctModels
        (
            bool solveFluidDynamics,
            bool solveEnergy
        );

        //- Update and print Courant number
        virtual void correctCourant();

        //- Update continuity errors of the fluid
        void correctContErrs();

        //- Print continuity error information
        void printContErrs();

        //- Computes the cumulated continuity error
        void calcCumulContErrs();


};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace solvers

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
