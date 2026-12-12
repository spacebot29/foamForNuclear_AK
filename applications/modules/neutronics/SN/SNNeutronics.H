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
    Foam::solvers::SNNeutronics

Description
    Multi-group discrete-ordinates (SN) neutron transport solver.
    Reference publications [@FIORINA201524] [@FIORINA201515226].

    For each energy group g and direction d of the quadrature set, the
    angular flux \f$\psi_{g,d}\f$ satisfies
    \f[
        \frac{1}{v_g} \frac{\partial \psi_{g,d}}{\partial t}
      + \nabla \cdot (\Omega_d \psi_{g,d}) + \Sigma_{t,g} \psi_{g,d}
      = S^E_{g,d} + S^I_{g,d} + \chi_{d,g} \sum_k \lambda_k C_k
    \f]
    with the total cross section \f$\Sigma_{t,g}\f$ (removal plus in-group
    scattering of moment 0), the extra-group and in-group scattering and
    prompt fission sources \f$S^E\f$ and \f$S^I\f$ of SNScatteringSource
    (scattering expanded in Legendre polynomials up to the
    legendreMoments of the cross sections) and the precursors \f$C_k\f$ of
    delayedNeutronPrecursors. The scalar flux of a group is the weighted
    sum of its angular fluxes, with the weights of SNQuadrature normalised
    to 1.

    The solver uses the solve sequence of spatialNeutronics, with its own
    steps for the scalar fluxes, the keff Aitken extrapolation and its log
    lines: the precursor equations are solved before the outer iterations,
    with the fluxes of the last call (in eigenvalue mode normalised first to
    the target power on the current cross sections and cell volumes, as in
    the other spatial solvers), and in transient mode again after each outer
    iteration, with its fluxes; the one-group flux is the sum of the scalar
    fluxes before the eigenvalue normalisation. In each outer iteration
    every group runs inner iterations over all directions until their
    residual is below innToOutTolerance times the outer residual or
    maxInnerIter iterations are done. In transient mode the first call of
    the run whose outer iterations stop at maxNeutronIterations with the
    residual above neutronIterationResidual prints a warning
    (warnIterationLimit() of spatialNeutronics).

    With an entry for the region in meshDeformation of system/regionsDict,
    deformMesh() moves the mesh (deformMesh() of the base class solver) and
    then computes the face fluxes Omega_d . S_f of every direction again from
    the faces of the moved mesh. Earlier versions kept those of the mesh read
    at the start of the run, so the streaming term used the face areas of
    that mesh with the cell volumes of the moved one.

    Fields, besides those of spatialNeutronics (neutroSource and
    delayedNeutroSource are written; there is no fluxStar<g>):
    \table
        Name                | Unit   | Read       | Written
        angularFlux_<g>_d<d> | 1/m2/s | if present | yes
        facePhi              | m2     | no         | no
    \endtable

    The angular flux of group g and direction d is angularFlux_<g>_d<d>.
    Earlier versions named it angularFlux_<g>_<d>, and OpenFOAM stores no
    old time for a field whose name ends in "_0" (it is the old-time name
    of another field), so direction 0 had a wrong time derivative in
    transients. A start time with angular-flux files of the old names and
    none of the new names stops with an error that gives the new names.

    Files read: constant/<region>/quadratureSet. fvSolution
    neutronTransport, read at every call: aitkenAccelerationEigenvalue
    (default false), innToOutTolerance (default 0.01) and maxInnerIter
    (default 3).

\mainauthor
    Carlo Fiorina <carlo.fiorina@outlook.com; carlo.fiorina@epfl.ch;>,
    EPFL (Switzerland): author of this file, SNNeutronics.C and the
    acceleration snippet that it includes
    (include/aitkenAccelerationEigenvalue.H), derived from the work of
    Manuele Aufiero, "Development of advanced simulation tools for
    circulating-fuel nuclear reactors", PhD dissertation, Politecnico di
    Milano

SourceFiles
    SNNeutronics.C

\par Documentation
    SNNeutronics.yaml

\*---------------------------------------------------------------------------*/

#ifndef SNNeutronics_H
#define SNNeutronics_H

#include "spatialNeutronics.H"
#include "SNQuadrature.H"
#include "SNScatteringSource.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace solvers
{

/*---------------------------------------------------------------------------*\
                          Class SNNeutronics Declaration
\*---------------------------------------------------------------------------*/

class SNNeutronics
:
    public spatialNeutronics
{
    // Private Data

        //- Discrete directions, their weights and the Legendre matrices,
        //  from constant/<region>/quadratureSet
        neutronicsModels::SNQuadrature quadrature_;

        //- Face flux "facePhi" [m2] of the direction being solved,
        //  Omega_d . S_f; looked up by the inletOutlet conditions
        surfaceScalarField facePhi_;

        //- Omega_d . S_f [m2] of every direction; not registered; computed
        //  again by deformMesh() after the mesh has moved
        PtrList<surfaceScalarField> facePhis_;

        //- Angular flux "angularFlux_<g>_d<d>" [1/m2/s] per energy group and
        //  direction; read if present, written
        List<PtrList<volScalarField>> angularFlux_;

        //- Scattering and prompt fission sources of the group being
        //  solved, per direction
        neutronicsModels::SNScatteringSource scatteringSource_;

        //- First keff of the Aitken series
        scalar keff0_;

        //- Second keff of the Aitken series
        scalar keff1_;

        //- Third keff of the Aitken series
        scalar keff2_;

        //- Number of keff values in the Aitken series (0 to 2)
        label aitkenIterCounter_;

        //- Number of Aitken extrapolations applied
        label aitkenIterNo_;

        //- aitkenAccelerationEigenvalue of fvSolution neutronTransport
        //  (default false), read at every call
        bool aitkenAccelerationEigenvalue_ = false;

        //- innToOutTolerance of fvSolution neutronTransport (default 0.01),
        //  read at every call: the inner iterations of a group stop when
        //  their residual is below this fraction of the outer residual
        scalar innToOutTolerance_ = 0.01;

        //- maxInnerIter of fvSolution neutronTransport (default 3), read at
        //  every call: maximum number of inner iterations per group
        label maxInnerIter_ = 3;


    // Private Member Functions

        //- Fields of the SN solver: neutroSource and delayedNeutroSource
        //  written; no fluxStar<g>, scatteringSourceExtra, Dalbedo or
        //  fluxStarAlbedo
        static fieldOptions SNFields();

        //- Name of the angular flux of group energyI and direction
        //  directionI, "angularFlux_<g>_d<d>"
        static word angularFluxName
        (
            const label energyI,
            const label directionI
        );

        //- Stop if the start time has angular-flux files with the names of
        //  earlier versions, "angularFlux_<g>_<d>", and none with the
        //  names of angularFluxName()
        void checkAngularFluxNames() const;

        //- Scalar flux flux_ [1/m2/s] of group energyI as the weighted sum
        //  of its angular fluxes
        void updateScalarFlux(const label energyI);

        //- Face fluxes facePhis_ [m2], Omega_d . S_f of every direction,
        //  from the face area vectors of the current mesh
        void updateFacePhis();

        //- Aitken extrapolation of keff_ from its values at three
        //  successive calls (SN/include/aitkenAccelerationEigenvalue.H)
        void aitkenAccelerationEigenvalue();

        // Steps of the solve sequence of spatialNeutronics

            //- Log line "Set XS fields... Done", then read
            //  aitkenAccelerationEigenvalue, innToOutTolerance and
            //  maxInnerIter of fvSolution neutronTransport
            virtual void readControls
            (
                const dictionary& neutronTransport
            ) override;

            //- Scalar flux flux_ [1/m2/s] of every group as the weighted sum
            //  of its angular fluxes
            virtual void updateFluxes() override;

            //- Scale flux_ and angularFlux_ by pTarget_/pTot, for the total
            //  power pTot [W]
            virtual void normalise(const scalar pTot) override;

            //- keff Aitken extrapolation (aitkenAccelerationEigenvalue
            //  true), in eigenvalue mode the scalar fluxes of the
            //  normalised angular fluxes, then the steps of the base class:
            //  liquid-fuel transport, fission source, precursors and
            //  delayed source
            virtual void beforeIterations() override;

            //- Nothing: SN builds no group operators; solveGroups()
            //  assembles the equation of each direction
            virtual void assembleGroupMatrices() override
            {}

            //- One outer iteration: for each group, the scattering and
            //  fission sources and the inner iterations, each solving the
            //  transport equation of every direction with the in-group
            //  source of that direction; then, in transient mode, the
            //  fission source of the new scalar fluxes. neutroResidual is
            //  set to the largest initial residual of the solves
            virtual void solveGroups(scalar& neutroResidual) override;

            //- Whether an outer iteration solves the precursors after the
            //  group equations: in transient mode only. In eigenvalue mode
            //  the precursors of beforeIterations() are kept, for solid
            //  fuel too
            virtual bool precursorsInIterations() const override;

            //- Log line "Neutron iteration no:  <n>" after an empty line
            virtual void printIterationStart
            (
                const label neutroIter
            ) const override;

            //- Log line "neutroResidual (neutroIter: <n>): <r> after Aitken
            //  no: <m>", with the number of keff extrapolations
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

            //- Nothing: SN has no discontinuity factors
            virtual void adjustDiscFactors() override
            {}

            //- True: the one-group flux of a call is the sum of the scalar
            //  fluxes of the last outer iteration, before the eigenvalue
            //  normalisation
            virtual bool oneGroupFluxBeforeNormalisation() const override
            {
                return true;
            }


public:

    //- Runtime type information
    TypeName("SNNeutronics");


    // Constructors

        //- Construct from the mesh of the neutronics region
        explicit SNNeutronics(dynamicFvMesh& mesh);

        //- No copy construct
        SNNeutronics(const SNNeutronics&) = delete;

        //- No copy assignment
        void operator=(const SNNeutronics&) = delete;


    //- Destructor
    virtual ~SNNeutronics() = default;


    // Member Functions

        //- Move the mesh as the base class solver does (meshDeformation of
        //  system/regionsDict); once the mesh has moved, compute the face
        //  fluxes of the directions again from its faces
        virtual void deformMesh() override;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace solvers
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
