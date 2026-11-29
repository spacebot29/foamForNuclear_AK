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
                          Class adjointDiffusionNeutronics Declaration
\*---------------------------------------------------------------------------*/

class adjointDiffusionNeutronics
:
    public neutronics
{
    // Private Data

        //- Group operators of the current call (time derivative, leakage,
        //  in-group fission and removal), assembled before the inner
        //  iterations and freed after them
        PtrList<fvMatrix<scalar>> groupMatrices_;


    // Private Member Functions

        //- Set result to the sum over the groups of w[g]*flux_[g],
        //  accumulated in ascending g after result *= 0 (adjointFlux_chiP_
        //  with w = chiPrompt, adjointFlux_chiD_ with w = chiDelayed)
        void weightedFluxSum
        (
            const PtrList<volScalarField>& w,
            volScalarField& result
        );

        //- Delayed term adjointPrec_beta_ [1/m2/s] of the adjoint group
        //  equations, sum over the precursor groups of Beta*adjointPrec
        void updateDelayedSource();

        //- In-scatter source scatteringSourceExtra_ of group energyI from
        //  the other groups, with the transposed scattering matrix
        void updateScatteringSource(const label energyI);

        //- Solve the adjoint precursor equations with the source
        //  lambda*adjointFlux_chiD_, then update adjointFlux_chiD_ and
        //  adjointPrec_beta_
        void updatePrecursors();

        //- Scale fluxStar_ by pTarget_/pTot, for the total power pTot [W],
        //  and set flux_ = fluxStar_/discFactor
        void normalise(const scalar pTot);

        //- Assemble the group operators of this call in groupMatrices_
        void assembleGroupMatrices();

        //- One inner iteration: each group equation solved (twice) with the
        //  explicit sources; neutroResidual is set to the largest initial
        //  residual of the first solves
        void solveGroups(scalar& neutroResidual);

        //- Update keff_ from the total power pTot [W] and the target power
        //  (include/calcKeff.H)
        void updateKeff(const scalar pTot);

        //- No copy construct
        adjointDiffusionNeutronics(const adjointDiffusionNeutronics&) = delete;

        //- No copy assignment
        void operator=(const adjointDiffusionNeutronics&) = delete;


protected:

    // Protected Data

        //- Cross sections
        neutronicsModels::neutronicsXS xs_;

        //- Adjoint flux "adjointFlux<g>" [1/m2/s] per energy group; read if
        //  present, written
        PtrList<volScalarField> flux_;

        //- Adjoint flux times discontinuity factor "adjointFluxStar<g>"
        //  [1/m2/s], the unknown of the group equations; read if present,
        //  written
        PtrList<volScalarField> fluxStar_;

        //- Template of flux_ and fluxStar_ "adjointDefaultFlux" [1/m2/s];
        //  must be read, written
        volScalarField defaultFlux_;

        //- In-scatter source of the current group from the other groups
        //  "scatteringSourceExtra" [1/m3/s]; not read, not written
        volScalarField scatteringSourceExtra_;

        //- Sum over the precursor groups of Beta*adjointPrec
        //  "adjointPrec_beta" [1/m2/s]; not read, written
        volScalarField adjointPrec_beta_;

        //- Sum over the groups of chiPrompt*adjointFlux "adjointFlux_chiP"
        //  [1/m2/s]; not read, not written
        volScalarField adjointFlux_chiP_;

        //- Sum over the groups of chiDelayed*adjointFlux "adjointFlux_chiD"
        //  [1/m2/s]; not read, not written
        volScalarField adjointFlux_chiD_;

        //- Adjoint delayed neutron precursors: adjointDefaultPrec,
        //  adjointPrecStar<k> and adjointPrec<k> [1/m2/s], created at the
        //  end of the member initialisation, before the fields of the
        //  constructor body
        neutronicsModels::delayedNeutronPrecursors precursors_;


public:

    //- Runtime type information
    TypeName("adjointDiffusionNeutronics");


    // Constructors

        //- Construct from the mesh of the neutronics region
        explicit adjointDiffusionNeutronics(dynamicFvMesh& mesh);


    //- Destructor
    virtual ~adjointDiffusionNeutronics() = default;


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

        //- Solve the adjoint neutronics of one call: inner iterations over
        //  the group and precursor equations, then power densities, keff in
        //  eigenvalue mode and the one-group flux
        virtual void correctPhysics() override;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
} //End namespace solvers
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
