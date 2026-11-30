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
    Foam::SP3Neutronics

Description
    Subclass for SP3 neutronics.
    Reference publications [@FIORINA201524] [@FIORINA201515226] [@FIORINA2017419].

\mainauthor of this file (and associated .C or included .H files):
    Carlo Fiorina <carlo.fiorina@outlook.com; carlo.fiorina@epfl.ch;>, EPFL (Switzerland)

SourceFiles
    SP3Neutronics.C

\*---------------------------------------------------------------------------*/

#ifndef SP3Neutronics_H
#define SP3Neutronics_H

#include "spatialNeutronics.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

namespace solvers
{

/*---------------------------------------------------------------------------*\
                          Class SP3Neutronics Declaration
\*---------------------------------------------------------------------------*/

class SP3Neutronics
:
    public spatialNeutronics
{
    // Private Data

        //- Template of fluxStar2_ "defaultFlux2" [1/m2/s]; must be read,
        //  written
        volScalarField defaultFlux2_;

        //- Second moment times discontinuity factor "fluxStar2<g>"
        //  [1/m2/s], unknown of the second-moment equations; read if
        //  present, written
        PtrList<volScalarField> fluxStar2_;

        //- integralPredictor of fvSolution neutronTransport (default
        //  false), read at every call
        bool integralPredictor_ = false;

        //- implicitPredictor of fvSolution neutronTransport (default
        //  false), read at every call
        bool implicitPredictor_ = false;

        //- aitkenAcceleration of fvSolution neutronTransport (default
        //  false), read at every call; SP3 ignores it and warns at the
        //  first time step
        bool aitkenAcceleration_ = false;


    // Private Member Functions

        //- Read the predictor flags and aitkenAcceleration of fvSolution
        //  neutronTransport
        virtual void readControls
        (
            const dictionary& neutronTransport
        ) override;

        //- Scalar flux [1/m2/s] of group energyI from the two moments,
        //  (fluxStar - 2 fluxStar2)/discFactor
        tmp<volScalarField> scalarFlux(const label energyI) const;

        //- Scalar fluxes from the two moments: flux = scalarFlux
        virtual void updateFluxes() override;

        //- Scale fluxStar_ and fluxStar2_ by pTarget_/pTot, for the total
        //  power pTot [W], and set flux_ to the scalar flux
        virtual void normalise(const scalar pTot) override;

        //- Liquid-fuel transport, fission source, precursors and delayed
        //  source, then the predictors of the fluxes in transient mode
        virtual void beforeIterations() override;

        //- Assemble the zeroth-moment group operators of this call (time
        //  derivative, leakage, removal) in groupMatrices_
        virtual void assembleGroupMatrices() override;

        //- One inner iteration: for each group, the zeroth-moment equation
        //  and then the second-moment equation, each solved twice with the
        //  explicit sources; neutroResidual is set to the largest initial
        //  residual of the first solves
        virtual void solveGroups(scalar& neutroResidual) override;

        //- Log line "neutroResidual (neutroIter: <n>): <r> after Aitken
        //  no: 0" (SP3 applies no Aitken extrapolation)
        virtual void printIterationResidual
        (
            const label neutroIter,
            const scalar neutroResidual
        ) const override;

        //- Log line "Final neutroResidual at neutroIter no <n>: <r> -
        //  pow:<P>"
        virtual void printFinalResidual
        (
            const label neutroIter,
            const scalar neutroResidual,
            const scalar pTot
        ) const override;

        //- Integral predictor of the fluxes, at every call in transient
        //  mode (SP3/include/integralPredictorSP3.H)
        void integralPredictor();

        //- Implicit predictor of the fluxes, at every call in transient
        //  mode (SP3/include/implicitPredictorSP3.H)
        void implicitPredictor();


public:

    //- Runtime type information
    TypeName("SP3Neutronics");


    // Constructors

        //- Construct from the mesh of the neutronics region
        explicit SP3Neutronics(dynamicFvMesh& mesh);

        //- No copy construct
        SP3Neutronics(const SP3Neutronics&) = delete;

        //- No copy assignment
        void operator=(const SP3Neutronics&) = delete;


    //- Destructor
    virtual ~SP3Neutronics() = default;


    // Member Functions

        //- Solve the neutronics of one call: the sequence of
        //  spatialNeutronics, with the warning that aitkenAcceleration is
        //  ignored after the controls are read
        virtual void correctPhysics() override;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
} // End namespace solvers
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
