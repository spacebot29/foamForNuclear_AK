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
    Foam::adjointDiffusionNeutronics

Description
    Derived class for adjointDiffusion neutronics.

\mainauthor of this file and the associated .C file:
    Equations: Jun Shi <junshi@berkeley.edu>
    Coding: Carlo Fiorina <carlo.fiorina@outlook.com; carlo.fiorina@epfl.ch;>, EPFL (Swizerland)

    The coding was not tested. Use at your own risk!

SourceFiles
    adjointDiffusionNeutronics.C

\*---------------------------------------------------------------------------*/

#ifndef adjointDiffusionNeutronics_H
#define adjointDiffusionNeutronics_H

#include "spatialNeutronics.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

namespace solvers
{

/*---------------------------------------------------------------------------*\
                          Class adjointDiffusionNeutronics Declaration
\*---------------------------------------------------------------------------*/

class adjointDiffusionNeutronics
:
    public spatialNeutronics
{
    // Private Data

        //- Sum over the precursor groups of Beta*adjointPrec
        //  "adjointPrec_beta" [1/m2/s]; not read, written
        volScalarField adjointPrec_beta_;

        //- Sum over the groups of chiPrompt*adjointFlux "adjointFlux_chiP"
        //  [1/m2/s]; not read, not written
        volScalarField adjointFlux_chiP_;

        //- Sum over the groups of chiDelayed*adjointFlux "adjointFlux_chiD"
        //  [1/m2/s]; not read, not written
        volScalarField adjointFlux_chiD_;


    // Private Member Functions

        //- Fields of the adjoint solver: prefix "adjoint", precursors in
        //  1/m2/s, no neutroSource and delayedNeutroSource
        static fieldOptions adjointFields();

        //- Delayed term adjointPrec_beta_ [1/m2/s] of the adjoint group
        //  equations, sum over the precursor groups of Beta*adjointPrec
        void updatePrecBeta();

        //- adjointFlux_chiP_, adjointPrec_beta_ and adjointFlux_chiD_ (in
        //  this order), then the liquid-fuel transport
        virtual void beforeIterations() override;

        //- Assemble the group operators of this call (time derivative,
        //  leakage, in-group fission and removal) in groupMatrices_
        virtual void assembleGroupMatrices() override;

        //- One inner iteration: each group equation solved (twice) with the
        //  explicit sources and the transposed scattering matrix;
        //  neutroResidual is set to the largest initial residual of the
        //  first solves
        virtual void solveGroups(scalar& neutroResidual) override;

        //- Solve the adjoint precursor equations with the source
        //  lambda*adjointFlux_chiD_, then update adjointFlux_chiD_ and
        //  adjointPrec_beta_
        virtual void updatePrecursors() override;

        //- Log lines "power: <P>" and "Final neutroResidual at neutroIter
        //  no <n>: <r> - pow:<P>" (two blanks before "no")
        virtual void printFinalResidual
        (
            const label neutroIter,
            const scalar neutroResidual,
            const scalar pTot
        ) const override;

        //- The adjoint writes no power to reactorState
        virtual void writePower(const scalar) override
        {}

        //- adjointFlux_chiP_, adjointFlux_chiD_ and adjointPrec_beta_ of
        //  the new fluxes and precursors
        virtual void endOfStep() override;


public:

    //- Runtime type information
    TypeName("adjointDiffusionNeutronics");


    // Constructors

        //- Construct from the mesh of the neutronics region
        explicit adjointDiffusionNeutronics(dynamicFvMesh& mesh);

        //- No copy construct
        adjointDiffusionNeutronics(const adjointDiffusionNeutronics&) = delete;

        //- No copy assignment
        void operator=(const adjointDiffusionNeutronics&) = delete;


    //- Destructor
    virtual ~adjointDiffusionNeutronics() = default;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
} //End namespace solvers
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
