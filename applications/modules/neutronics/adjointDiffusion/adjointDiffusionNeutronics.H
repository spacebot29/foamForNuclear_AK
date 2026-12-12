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
    Foam::solvers::adjointDiffusionNeutronics

Description
    Multi-group adjoint neutron diffusion solver on the solve sequence of
    spatialNeutronics: the diffusion operator with the transposed
    scattering, fission and delayed neutron terms. For each energy group g,
    with the adjoint flux \f$\phi^+_g\f$ = adjointFluxStar<g> over the
    discontinuity factor:
    \f[
        \frac{1}{v_g} \frac{\partial \phi^+_g}{\partial t}
      = \nabla \cdot (D_g \nabla \phi^+_g) - \Sigma_{r,g} \phi^+_g
      + \frac{(1 - \beta_{tot})}{k_{eff}} \nu\Sigma_{f,g}
        \sum_h \chi_{p,h} \phi^+_h
      + \frac{\nu\Sigma_{f,g}}{k_{eff}} \sum_k \beta_k C^+_k
      + \sum_{h \ne g} \Sigma_{g \to h} \phi^+_h
    \f]
    with the adjoint precursors \f$C^+_k\f$ of delayedNeutronPrecursors,
    whose source is \f$\lambda_k \sum_h \chi_{d,h} \phi^+_h\f$. The flux
    and precursor fields carry the prefix "adjoint" (adjointDefaultFlux,
    adjointFlux<g>, adjointFluxStar<g>, adjointPrec<k>); the solver
    creates no neutroSource or delayedNeutroSource and writes no power to
    reactorState. Eigenvalue mode only: with eigenvalueNeutronics false
    the constructor stops with FatalIOError, since a time-dependent adjoint
    runs backward in time. powerDensity and secondaryPowerDensity are
    computed from the adjoint fluxes: they have no physical meaning and
    are not to be mapped to other regions. The coding was not tested: use
    at your own risk.

    Fields, besides those of spatialNeutronics:
    \table
        Name             | Unit   | Read | Written
        adjointPrec_beta | 1/m2/s | no   | yes
        adjointFlux_chiP | 1/m2/s | no   | no
        adjointFlux_chiD | 1/m2/s | no   | no
    \endtable

\mainauthor
    Jun Shi <junshi@berkeley.edu> (equations); Carlo Fiorina
    <carlo.fiorina@outlook.com; carlo.fiorina@epfl.ch;>, EPFL (Switzerland)
    (coding)

SourceFiles
    adjointDiffusionNeutronics.C

\par Documentation
    adjointDiffusionNeutronics.yaml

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

        //- Operator of group energyI: leakage and removal (eigenvalue mode,
        //  explicit fission source). Its albedoSP3 patches read Dalbedo,
        //  which the caller sets to D of the group first
        virtual tmp<fvMatrix<scalar>> groupOperator
        (
            const label energyI
        ) const override;

        //- One inner iteration: each group equation solved once with the
        //  explicit sources and the transposed scattering matrix;
        //  neutroResidual is set to the largest initial residual of the
        //  solves
        virtual void solveGroups(scalar& neutroResidual) override;

        //- Solve the adjoint precursor equations with the source
        //  lambda*adjointFlux_chiD_, then update adjointFlux_chiD_ and
        //  adjointPrec_beta_
        virtual void updatePrecursors() override;

        //- The adjoint precursors are solved in the inner iteration only
        //  (beforeIterations() does not solve them): always true
        virtual bool precursorsInIterations() const override
        {
            return true;
        }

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

} // End namespace solvers
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
