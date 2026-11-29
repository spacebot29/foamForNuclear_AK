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

#include "neutronics.H"
#include "neutronicsXS.H"
#include "delayedNeutronPrecursors.H"
#include "fvc.H"
#include "fvMatrices.H"
#include "dynamicFvMesh.H"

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
    public neutronics
{
    // Private Data

        //- integralPredictor of fvSolution neutronTransport (default
        //  false), read at every call
        bool integralPredictor_ = false;

        //- implicitPredictor of fvSolution neutronTransport (default
        //  false), read at every call
        bool implicitPredictor_ = false;

        //- Zeroth-moment group operators of the current call (time
        //  derivative, leakage, removal), assembled before the inner
        //  iterations and freed after them
        PtrList<fvMatrix<scalar>> groupMatrices_;


    // Private Member Functions

        //- Read the predictor flags of fvSolution neutronTransport (the
        //  aitkenAcceleration warning is printed by correctPhysics())
        void readControls(const dictionary& neutronTransport);

        //- Fission source neutroSource_ [1/m3/s], sum over the groups of
        //  nuSigmaEff*flux (include/initializeNeutroSource.H)
        void updateFissionSource();

        //- Delayed neutron source delayedNeutroSource_ [1/m3/s], sum over
        //  the precursor groups of lambda*prec
        void updateDelayedSource();

        //- In-scatter source scatteringSourceExtra_ [1/m3/s] of group
        //  energyI from the other groups (include/calcScatteringSource.H)
        void updateScatteringSource(const label energyI);

        //- Solve the precursor equations with the fission source, then
        //  update the delayed neutron source
        void updatePrecursors();

        //- Scalar flux [1/m2/s] of group energyI from the two moments,
        //  (fluxStar - 2 fluxStar2)/discFactor
        tmp<volScalarField> scalarFlux(const label energyI) const;

        //- Scale fluxStar_ and fluxStar2_ by pTarget_/pTot, for the total
        //  power pTot [W], and set flux_ to the scalar flux
        void normalise(const scalar pTot);

        //- Assemble the zeroth-moment group operators of this call in
        //  groupMatrices_
        void assembleGroupMatrices();

        //- One inner iteration: for each group, the zeroth-moment equation
        //  and then the second-moment equation, each solved twice with the
        //  explicit sources; neutroResidual is set to the largest initial
        //  residual of the first solves
        void solveGroups(scalar& neutroResidual);

        //- Update keff_ from the total power pTot [W] and the target power
        //  (include/calcKeff.H)
        void updateKeff(const scalar pTot);

        //- Integral predictor of the fluxes, at every call in transient
        //  mode (SP3/include/integralPredictorSP3.H)
        void integralPredictor();

        //- Implicit predictor of the fluxes, at every call in transient
        //  mode (SP3/include/implicitPredictorSP3.H)
        void implicitPredictor();

        //- No copy construct
        SP3Neutronics(const SP3Neutronics&) = delete;

        //- No copy assignment
        void operator=(const SP3Neutronics&) = delete;


protected:

    // Protected Data

        //- Cross sections
        neutronicsModels::neutronicsXS xs_;

        //- Scalar neutron flux "flux<g>" [1/m2/s] per energy group; read if
        //  present, written
        PtrList<volScalarField> flux_;

        //- Zeroth moment times discontinuity factor "fluxStar<g>"
        //  [1/m2/s], unknown of the zeroth-moment equations; read if
        //  present, written
        PtrList<volScalarField> fluxStar_;

        //- Second moment times discontinuity factor "fluxStar2<g>"
        //  [1/m2/s], unknown of the second-moment equations; read if
        //  present, written
        PtrList<volScalarField> fluxStar2_;

        //- Template of flux_ and fluxStar_ "defaultFlux" [1/m2/s]; must be
        //  read, written
        volScalarField defaultFlux_;

        //- Template of fluxStar2_ "defaultFlux2" [1/m2/s]; must be read,
        //  written
        volScalarField defaultFlux2_;

        //- Fission source "neutroSource" [1/m3/s]; not read, not written
        volScalarField neutroSource_;

        //- Delayed neutron source "delayedNeutroSource" [1/m3/s]; not
        //  read, not written
        volScalarField delayedNeutroSource_;

        //- In-scatter source of the current group from the other groups
        //  "scatteringSourceExtra" [1/m3/s]; not read, not written
        volScalarField scatteringSourceExtra_;

        //- Delayed neutron precursors: defaultPrec, precStar<k> and
        //  prec<k> [1/m3], created at the end of the member
        //  initialisation, before the fields of the constructor body
        neutronicsModels::delayedNeutronPrecursors precursors_;


public:

    //- Runtime type information
    TypeName("SP3Neutronics");


    // Constructors

        //- Construct from the mesh of the neutronics region
        explicit SP3Neutronics(dynamicFvMesh& mesh);


    //- Destructor
    virtual ~SP3Neutronics() = default;


    // Member Functions

        //- Return fluxes
        virtual const PtrList<volScalarField>& fluxes() const override
        {
            return flux_;
        }

        //- Return precursors
        virtual const PtrList<volScalarField>& precursors() const override
        {
            return precursors_.prec();
        }

        //- Return power
        virtual scalar power() const override
        {
            scalar pTot = 0;

            forAll(flux_, energyI)
            {
                pTot += fvc::domainIntegrate
                (
                    flux_[energyI] * xs_.sigmaPow()[energyI]
                ).value();
            }
            return pTot;
        }

        //- Solve the neutronics of one call: inner iterations over the
        //  zeroth- and second-moment group equations and the precursor
        //  equations, then power densities, keff in eigenvalue mode and
        //  the one-group flux
        virtual void correctPhysics() override;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
} // End namespace solvers
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
