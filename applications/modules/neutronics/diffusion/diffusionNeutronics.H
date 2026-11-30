/*--------------------------------------------------------------------------*\
|       ______ ______ _   __    |                                            |
|      / ____// ____// | / /    | foamForNuclear                             |
|     / /_   / /_   /  |/ /     | Website: https://gitlab.com/foamForNuclear |
|    / __/  / __/  / /|  /      |                                            |
|   /_/    /_/    /_/ |_/       |                                            |
|  Copyright (C) 2015 - 2022 EPFL                                            |
|                                                                            |
|  Built on OpenFOAM v2512                                                   |
|  Copyright 2011-2016 OpenFOAM Foundation, 2017-2025 OpenCFD Ltd.           |
------------------------------------------------------------------------------
License
    This file is part of foamForNuclear.

    foamForNuclear is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 2 of the License, or (at your
    option) any later version.

    foamForNuclear is distributed in the hope that it will be useful, but WITHOUT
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
    Foam::solvers::diffusionNeutronics

Description
    Multi-group neutron diffusion solver on the solve sequence of
    spatialNeutronics. Reference publications [@FIORINA201524]
    [@FIORINA201515226] [@FIORINA2016212].

    For each energy group g, with the flux \f$\phi_g\f$ = fluxStar<g> over
    the discontinuity factor:
    \f[
        \frac{1}{v_g} \frac{\partial \phi_g}{\partial t}
      = \nabla \cdot (D_g \nabla \phi_g) - \Sigma_{r,g} \phi_g
      + \frac{\chi_{p,g}}{k_{eff}} (1 - \beta_{tot})
        \sum_h \nu\Sigma_{f,h} \phi_h
      + \chi_{d,g} \sum_k \lambda_k C_k
      + \sum_{h \ne g} \Sigma_{h \to g} \phi_h + S_g
    \f]
    with the precursors \f$C_k\f$ of delayedNeutronPrecursors and the
    external source \f$S_g\f$ (externalSourceFlux<g> times the modulation
    of the externalSource dictionary, with externalSourceNeutronics). In
    transient mode the in-group fission is implicit; the fission source of
    the other groups, the delayed source and the in-scatter source are
    explicit and updated in the inner iterations. In eigenvalue mode the
    time derivative is dropped, the whole fission source is explicit and
    keff follows from the power after each call.

    Fields, besides those of spatialNeutronics:
    \table
        Name                      | Unit   | Read       | Written
        defaultExternalSourceFlux | 1/m3/s | if present | yes
        externalSourceFlux<g>     | 1/m3/s | if present | see below
    \endtable
    externalSourceFlux<g> is written with externalSourceNeutronics.

    fvSolution neutronTransport, read at every call: integralPredictor,
    implicitPredictor and aitkenAcceleration (default false each).

\mainauthor
    Carlo Fiorina <carlo.fiorina@outlook.com; carlo.fiorina@epfl.ch;>,
    EPFL (Switzerland); Thomas Guilbaud <thomas.guilbaud@epfl.ch>,
    EPFL/Transmutex SA (Switzerland): authors of this file,
    diffusionNeutronics.C and the acceleration snippets that it includes
    (include/aitkenAcceleration.H, include/integralPredictor.H,
    include/implicitPredictor.H)

SourceFiles
    diffusionNeutronics.C

\par Documentation
    diffusionNeutronics.yaml

\*---------------------------------------------------------------------------*/

#ifndef diffusionNeutronics_H
#define diffusionNeutronics_H

#include "spatialNeutronics.H"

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
    public spatialNeutronics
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

        //- Template of externalSourceFlux_ "defaultExternalSourceFlux"
        //  [1/m3/s]; read if present, written
        volScalarField defaultExternalSourceFlux_;

        //- External neutron source "externalSourceFlux<g>" [1/m3/s] per
        //  energy group; read if present, written with
        //  externalSourceNeutronics
        PtrList<volScalarField> externalSourceFlux_;

        //- Factor [-] of the external source in the current call: value of
        //  the externalSourceModulation time profile, 1 without it; set by
        //  assembleGroupMatrices() once per call
        scalar externalSourceModulation_ = 1.0;

        //- Aitken state of the current call
        aitkenState aitken_;


    // Private Member Functions

        //- Read the acceleration flags of fvSolution neutronTransport and
        //  reset the Aitken state
        virtual void readControls
        (
            const dictionary& neutronTransport
        ) override;

        //- Operator of group energyI: time derivative, leakage, in-group
        //  fission and removal, external source. Its albedoSP3 patches read
        //  Dalbedo, which the caller sets to D of the group first
        virtual tmp<fvMatrix<scalar>> groupOperator
        (
            const label energyI
        ) const override;

        //- External source modulation of this call, then the group
        //  operators of spatialNeutronics (transient mode)
        virtual void assembleGroupMatrices() override;

        //- One inner iteration: the Aitken extrapolation if enabled, then
        //  each group equation solved (twice) with the explicit sources;
        //  neutroResidual is set to the largest initial residual of the
        //  first solves
        virtual void solveGroups(scalar& neutroResidual) override;

        //- Log lines "power: <P>" and "Final neutroResidual at neutroIter
        //  no <n>: <r> - pow:<P>"
        virtual void printFinalResidual
        (
            const label neutroIter,
            const scalar neutroResidual,
            const scalar pTot
        ) const override;

        //- Integral predictor of the fluxes, at every call in transient
        //  mode (diffusion/include/integralPredictor.H)
        virtual void integralPredictor() override;

        //- Implicit predictor of the fluxes, at every call in transient
        //  mode (diffusion/include/implicitPredictor.H)
        virtual void implicitPredictor() override;

        //- Intra-step Aitken extrapolation of fluxStar_
        //  (diffusion/include/aitkenAcceleration.H)
        void aitkenAcceleration();


public:

    //- Runtime type information
    TypeName("diffusionNeutronics");


    // Constructors

        //- Construct from the mesh of the neutronics region
        explicit diffusionNeutronics(dynamicFvMesh& mesh);

        //- No copy construct
        diffusionNeutronics(const diffusionNeutronics&) = delete;

        //- No copy assignment
        void operator=(const diffusionNeutronics&) = delete;


    //- Destructor
    virtual ~diffusionNeutronics() = default;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace solvers
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
