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
    Foam::diffusionNeutronics

Description
    Subclass for diffusion neutronics.
    Reference publications [@FIORINA201524] [@FIORINA201515226] [@FIORINA2016212].

The module solves the multi-group diffusion equations:

$$
\begin{align}
    \frac{1}{v_g} \frac{\partial \phi_g}{\partial t} = &
        \nabla D_g \nabla \phi_g
        + \frac{\chi_{p,g}}{k_{eff}} (1-\beta_{tot}) \nu \Sigma_{f,g} \phi_g \\
        & - \Sigma_{r,g} \phi_g
        + \frac{\chi_{p,g}}{k_{eff}} (1-\beta_{tot}) S_{n,g} \\
        & + \chi_{d,g} S_d
        + S_{s,g}
        + S_g
        \quad \forall g \in [1; G]
\end{align}
$$

$$
    \frac{\partial C_k}{\partial t} + \nabla \cdot (\mathbf{u} C_k) =
        \frac{\beta_k}{k_{eff}} \sum_h \nu \Sigma_{f,h} \phi_h
        - \lambda_k C_k
        \quad \forall k \in [1; N]
$$

with the explicit source term:

$$
\begin{align}
    S_{n,g} & = \sum_{h \neq g} \nu \Sigma_{f,h} \phi_h \\
    S_d     & = \sum_k \lambda_k C_k \\
    S_{s,g} & = \sum_{h \neq g} \Sigma_{h \rightarrow g} \phi_h
\end{align}
$$

\vartable
    \phi_g         | Neutron flux for the gth energy group
    C_k            | Concentration of the kth delayed neutron precursor group
    D_g            | Neutron diffusion coefficient for the gth energy group
    \chi_{p,g}     | Prompt neutron yield for the gth energy group
    \chi_{d,g}     | Delayed neutron yield for the ith energy group
    k_{eff}        | Effective multiplication factor
    \beta_{tot}    | Total delayed neutron fraction
    \beta_k        | Delayed neutron fraction for the kth delayed neutron precursor group
    \nu            | Average number of neutrons per fission
    \Sigma_{f,g}   | Fission cross section for the gth energy group
    \Sigma_{r,g}   | Removal (disappearance) cross section for the gth energy group
    \Sigma_{h \rightarrow g} | Group-transfer cross section from the hth to the gth energy group
    S_{n,g}        | Fission neutron source from neutron energy groups others than the gth
    S_d            | Delayed neutron source
    S_{s,g}        | Scattering neutron source from neutron energy groups others than the gth
    S_g            | External neutron source for the gth energy group
    \mathbf{u}     | Fuel velocity
    v_g            | Average neutron velocity for the gth energy group
    \lambda_k      | Decay constant for the kth delayed neutron precursor group
\endvartable


Usage

    In the neutronicsProperties file, for keff calculation in a critical
    reactor:
    \verbatim
        eigenvalueNeutronics        true;
    \endverbatim

    For a subcritical reactor driven by an external neutron source:
    \verbatim
        eigenvalueNeutronics        false;
        externalSourceNeutronics    true;
    \endverbatim


SourceFiles
    diffusionNeutronics.C

\mainauthor of this file (and associated .C or included .H files):
    Carlo Fiorina <carlo.fiorina@outlook.com; carlo.fiorina@epfl.ch;>, EPFL (Switzerland);
    Thomas Guilbaud <thomas.guilbaud@epfl.ch>, EPFL/Transmutex SA (Switzerland)


\*---------------------------------------------------------------------------*/


#ifndef diffusionNeutronics_H
#define diffusionNeutronics_H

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
                          Class diffusionNeutronics Declaration
\*---------------------------------------------------------------------------*/

class diffusionNeutronics
:
    public neutronics
{
    // Private Data Types

        //- State of the intra-step Aitken extrapolation of the inner
        //  iterations (diffusion/include/aitkenAcceleration.H), reset at
        //  every call of correctPhysics()
        struct aitkenState
        {
            //- Inner iterations since the last extrapolation (0 to 2)
            label counter = 0;

            //- Extrapolations done in this call
            label no = 0;

            //- Whether the last three integrals allow an extrapolation
            bool yesNo = true;

            //- Volume integral of fluxStar<g> [m/s] per group, first of
            //  three consecutive inner iterations
            scalarList i0;

            //- Volume integral of fluxStar<g> [m/s] per group, second of
            //  three consecutive inner iterations
            scalarList i1;

            //- Volume integral of fluxStar<g> [m/s] per group, third of
            //  three consecutive inner iterations
            scalarList i2;
        };


    // Private Data

        //- integralPredictor of fvSolution neutronTransport (default
        //  false), read at every call
        bool integralPredictor_ = false;

        //- implicitPredictor of fvSolution neutronTransport (default
        //  false), read at every call
        bool implicitPredictor_ = false;

        //- aitkenAcceleration of fvSolution neutronTransport (default
        //  false), read at every call
        bool aitkenAcceleration_ = false;

        //- Aitken state of the current call
        aitkenState aitken_;

        //- Group operators of the current call (time derivative, leakage,
        //  in-group fission and removal, external source), assembled
        //  before the inner iterations and freed after them
        PtrList<fvMatrix<scalar>> groupMatrices_;


    // Private Member Functions

        //- Read the acceleration flags of fvSolution neutronTransport and
        //  reset the Aitken state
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

        //- Scale fluxStar_ by pTarget_/pTot, for the total power pTot [W],
        //  and set flux_ = fluxStar_/discFactor
        void normalise(const scalar pTot);

        //- Assemble the group operators of this call in groupMatrices_
        void assembleGroupMatrices();

        //- One inner iteration: the Aitken extrapolation if enabled, then
        //  each group equation solved (twice) with the explicit sources;
        //  neutroResidual is set to the largest initial residual of the
        //  first solves
        void solveGroups(scalar& neutroResidual);

        //- Update keff_ from the total power pTot [W] and the target power
        //  (include/calcKeff.H)
        void updateKeff(const scalar pTot);

        //- Integral predictor of the fluxes, at every call in transient
        //  mode (diffusion/include/integralPredictor.H)
        void integralPredictor();

        //- Implicit predictor of the fluxes, at every call in transient
        //  mode (diffusion/include/implicitPredictor.H)
        void implicitPredictor();

        //- Intra-step Aitken extrapolation of fluxStar_
        //  (diffusion/include/aitkenAcceleration.H)
        void aitkenAcceleration();

        //- No copy construct
        diffusionNeutronics(const diffusionNeutronics&) = delete;

        //- No copy assignment
        void operator=(const diffusionNeutronics&) = delete;


protected:

    // Protected Data

        //- Cross sections
        neutronicsModels::neutronicsXS xs_;

        //- Neutron flux "flux<g>" [1/m2/s] per energy group; read if
        //  present, written
        PtrList<volScalarField> flux_;

        //- Flux times discontinuity factor "fluxStar<g>" [1/m2/s], the
        //  unknown of the group equations; read if present, written
        PtrList<volScalarField> fluxStar_;

        //- External neutron source "externalSourceFlux<g>" [1/m3/s] per
        //  energy group; read if present, written with
        //  externalSourceNeutronics
        PtrList<volScalarField> externalSourceFlux_;

        //- Template of flux_ and fluxStar_ "defaultFlux" [1/m2/s]; must be
        //  read, written
        volScalarField defaultFlux_;

        //- Template of externalSourceFlux_ "defaultExternalSourceFlux"
        //  [1/m3/s]; read if present, written
        volScalarField defaultExternalSourceFlux_;

        //- Fission source "neutroSource" [1/m3/s]; not read, not written
        volScalarField neutroSource_;

        //- Delayed neutron source "delayedNeutroSource" [1/m3/s]; not
        //  read, not written
        volScalarField delayedNeutroSource_;

        //- In-scatter source of the current group from the other groups
        //  "scatteringSourceExtra" [1/m3/s]; not read, not written
        volScalarField scatteringSourceExtra_;

        //- Delayed neutron precursors: defaultPrec, precStar<k> and
        //  prec<k> [1/m3], created after the other fields of the class
        neutronicsModels::delayedNeutronPrecursors precursors_;


public:

    //- Runtime type information
    TypeName("diffusionNeutronics");


    // Constructors

        //- Construct from the mesh of the neutronics region
        explicit diffusionNeutronics(dynamicFvMesh& mesh);


    //- Destructor
    virtual ~diffusionNeutronics() = default;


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
        //  group and precursor equations, then power densities, keff in
        //  eigenvalue mode and the one-group flux
        virtual void correctPhysics() override;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
} //End namespace solvers
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
