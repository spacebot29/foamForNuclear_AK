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
    Foam::solvers::spatialNeutronics

Description
    Abstract base class of the spatial neutronics solvers: cross sections,
    flux fields, explicit sources, delayed neutron precursors, power and
    keff, and the solve sequence of one call of correctPhysics():

    - power at the start of the time step (time-step control; first call
      of the step), XS update, controls of fvSolution
      neutronTransport (neutronIterationResidual, default 1e-5;
      maxNeutronIterations, default 10; solver flags in readControls());
    - fluxes from their moments (updateFluxes()); in eigenvalue mode the
      fluxes of the previous call normalised to the target power on the
      current cross sections and cell volumes, so that keff is the ratio
      of two powers on one operator (at the first call of a run, the
      initial fluxes);
    - solver steps before the inner iterations (beforeIterations()) and,
      in transient mode, the group operators of the call
      (assembleGroupMatrices()); in eigenvalue mode, on a non-orthogonal
      mesh (so that the explicit non-orthogonal correction of a corrected
      Laplacian follows the inner iterations), and in SP3 when the zeroth
      moments have albedoSP3 patches (assembleAtSolve()), each group
      operator is assembled just before its solve;
    - inner iterations: group equations (solveGroups()) and precursors
      (updatePrecursors()), until the largest initial residual of the
      group solves is below neutronIterationResidual or
      maxNeutronIterations is reached; one iteration in eigenvalue mode,
      where the precursors keep the solve of beforeIterations()
      (precursorsInIterations()); the largest initial residual of the
      group solves of all the iterations is the residual of the call for
      the coupling loops (getResidual()); in transient mode a warning the
      first time in the run that a call stops at maxNeutronIterations
      with the residual above neutronIterationResidual
      (warnIterationLimit());
    - power densities and total power (the log lines give this power); in
      eigenvalue mode keff from the total and target powers, fluxes and
      power densities normalised to the target power, discontinuity
      factors adjusted and the target power in reactorState; in transient
      mode the total power in reactorState; one-group flux (after the
      eigenvalue normalisation, so that it is the sum of the written
      flux<g>).

    Power and keff (updatePowerDensities(), updateKeff()):
    \f[
        q = \sum_g \Sigma_{pow,g} \phi_g , \qquad
        P = \int_V q \, dV , \qquad
        k_{eff} \leftarrow k_{eff} \frac{P}{P_{target}}
    \f]
    with keff limited to [0.1, 5] (a warning at every step that limits
    it); powerDensity is \f$(1 - x_s) q/\epsilon_f\f$ and
    secondaryPowerDensity \f$x_s q/\epsilon_s\f$, with the fuel fraction
    \f$\epsilon_f\f$, the secondary-structure fraction \f$\epsilon_s\f$
    (each at least 1e-15) and the fraction \f$x_s\f$ of the power deposited
    in that structure, from the cross sections.

    Files read: system/<region>/fvSolution, sub-dictionary
    neutronTransport (required; entries optional), at every call;
    constant/<region>/neutronicsProperties (ScNoTurbulent, default 1, used
    with liquid fuel). The cross sections (XS) read
    constant/<region>/nuclearData, their entries of neutronicsProperties
    and constant/<region>/CRmove.

    Fields, registered on the mesh of the neutronics region (name prefix
    "adjoint" for the adjoint solver: adjointDefaultFlux, adjointFlux<g>,
    adjointFluxStar<g>):
    \table
        Name                  | Unit    | Read       | Written
        defaultFlux           | 1/m2/s  | must       | yes
        flux<g>               | 1/m2/s  | if present | yes
        fluxStar<g>           | 1/m2/s  | if present | yes
        neutroSource          | 1/m3/s  | no         | sourceWrite
        delayedNeutroSource   | 1/m3/s  | no         | sourceWrite
        scatteringSourceExtra | 1/m3/s  | no         | no
    \endtable

    flux<g> and fluxStar<g> are copies of defaultFlux unless their files
    exist. Each solver creates only the fields it uses (fieldOptions). The
    precursor fields belong to delayedNeutronPrecursors.

    All four solvers (diffusion, SP3, SN, adjoint) use this sequence. SN
    replaces the steps that depend on its unknowns: scalar fluxes from the
    angular fluxes (updateFluxes()), the keff Aitken extrapolation and the
    scalar fluxes of the normalised angular fluxes before the precursor
    solve (beforeIterations()), no group operators and no discontinuity
    factors; the log lines are those of the sequence.

    In eigenvalue mode the group equations have no time derivative and the
    precursor equations are solved once per call, so that no old-time level
    of the fluxes and precursors is stored (or written, with a ddt scheme
    that writes them, such as backward or CrankNicolson).

\mainauthor
    Carlo Fiorina <carlo.fiorina@outlook.com; carlo.fiorina@epfl.ch;>,
    EPFL (Switzerland); Thomas Guilbaud <thomas.guilbaud@epfl.ch>,
    EPFL/Transmutex SA (Switzerland): authors of the diffusion solver and
    of include/initializeNeutroSource.H, include/calcScatteringSource.H and
    include/calcKeff.H, from which the solve sequence, the shared fields,
    the source updates and updateKeff() were moved;
    Jun Shi <junshi@berkeley.edu> (equations) and Carlo Fiorina (coding):
    authors of the adjoint diffusion solver, from which weightedFluxSum()
    and the transposed scattering source were moved

\contribution
    Carlo Fiorina <carlo.fiorina@tamu.edu>, Texas A&M University (USA):
    one solve sequence for the spatial solvers

SourceFiles
    spatialNeutronics.C

\par Documentation
    spatialNeutronics.yaml

\*---------------------------------------------------------------------------*/

#ifndef spatialNeutronics_H
#define spatialNeutronics_H

#include "neutronics.H"
#include "XS.H"
#include "delayedNeutronPrecursors.H"
#include "fvMatrices.H"
#include "dynamicFvMesh.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace solvers
{

/*---------------------------------------------------------------------------*\
                      Class spatialNeutronics Declaration
\*---------------------------------------------------------------------------*/

class spatialNeutronics
:
    public neutronics
{
public:

    // Public Data Types

        //- Fields that differ between the spatial solvers; the defaults
        //  are those of the diffusion and SP3 solvers
        struct fieldOptions
        {
            //- Prefix of the field names: empty, or "adjoint"
            word prefix;

            //- Dimensions of the precursor fields; change them with
            //  reset(), since dimensionSet::operator= only checks that the
            //  dimensions are equal
            dimensionSet precursorDims = dimless/dimVol;

            //- Write option of neutroSource and delayedNeutroSource
            IOobject::writeOption sourceWrite = IOobject::NO_WRITE;

            //- Create fluxStar<g> (not SN)
            bool fluxStar = true;

            //- Create neutroSource and delayedNeutroSource (not the
            //  adjoint)
            bool sources = true;

            //- Create scatteringSourceExtra (not SN)
            bool scatteringSourceExtra = true;

            //- Create the albedo work fields Dalbedo and fluxStarAlbedo of
            //  the base class (not SN)
            bool albedo = true;

            //- Default construct: the fields of diffusion and SP3
            fieldOptions() = default;

            //- Copy construct (declared, since the deleted copy assignment
            //  makes the implicit copy constructor deprecated)
            fieldOptions(const fieldOptions&) = default;

            //- No copy assignment: it would only check that precursorDims
            //  are equal (dimensionSet::operator=)
            fieldOptions& operator=(const fieldOptions&) = delete;
        };


private:

    // Private Member Functions

        //- Work field "name" [1/m3/s] on mesh: zero, zeroGradient patches,
        //  not read, written with writeOpt; empty if create is false
        static autoPtr<volScalarField> newSourceField
        (
            const fvMesh& mesh,
            const word& name,
            const bool create,
            const IOobject::writeOption writeOpt
        );


protected:

    // Protected Data Types

        //- State of the intra-step Aitken extrapolation of the inner
        //  iterations (diffusion/include/aitkenAcceleration.H,
        //  SP3/include/aitkenAccelerationSP3.H), reset at every call of
        //  correctPhysics()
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

            //- Start state of a call with nGroups energy groups
            void reset(const label nGroups)
            {
                counter = 0;
                no = 0;
                yesNo = true;
                i0 = scalarList(nGroups, Zero);
                i1 = scalarList(nGroups, Zero);
                i2 = scalarList(nGroups, Zero);
            }
        };


    // Protected Data

        //- Cross sections
        XS xs_;

        //- Template of flux_ and fluxStar_ "defaultFlux" [1/m2/s]; must be
        //  read, written
        volScalarField defaultFlux_;

        //- Neutron flux "flux<g>" [1/m2/s] per energy group; read if
        //  present, written
        PtrList<volScalarField> flux_;

        //- Flux times discontinuity factor "fluxStar<g>" [1/m2/s], the
        //  unknown of the group equations; read if present, written; empty
        //  for SN
        PtrList<volScalarField> fluxStar_;

        //- Fission source "neutroSource" [1/m3/s], sum over the groups of
        //  nuSigmaEff*flux; not read; empty for the adjoint
        autoPtr<volScalarField> neutroSourcePtr_;

        //- Delayed neutron source "delayedNeutroSource" [1/m3/s], sum over
        //  the precursor groups of lambda*prec; not read; empty for the
        //  adjoint
        autoPtr<volScalarField> delayedNeutroSourcePtr_;

        //- In-scatter source of the current group from the other groups
        //  "scatteringSourceExtra" [1/m3/s]; not read, not written; empty
        //  for SN
        autoPtr<volScalarField> scatteringSourceExtraPtr_;

        //- Delayed neutron precursors: defaultPrec, precStar<k> and
        //  prec<k>, created at the end of the member initialisation, before
        //  the fields of the constructor body
        neutronicsModels::delayedNeutronPrecursors precursors_;

        //- Group operators of the current call in transient mode,
        //  assembled before the inner iterations and freed after them;
        //  empty when each operator is assembled just before its solve
        //  (assembleAtSolve())
        PtrList<fvMatrix<scalar>> groupMatrices_;

        //- Whether the mesh has non-orthogonal faces (non-zero
        //  non-orthogonal correction vectors on internal or coupled
        //  faces), set at every call (the mesh can move). The explicit
        //  non-orthogonal correction of a corrected Laplacian is computed
        //  from the flux at assembly, so that an operator kept over the
        //  inner iterations would keep the correction of the flux at the
        //  start of the call
        bool nonOrthogonalMesh_ = false;

        //- neutronIterationResidual of fvSolution neutronTransport
        //  (default 1e-5), read at every call
        scalar neutronIterationResidual_;

        //- maxNeutronIterations of fvSolution neutronTransport (default
        //  10), read at every call
        label maxNeutronIterations_;

        //- Turbulent Schmidt number of the liquid-fuel precursor
        //  diffusivity (ScNoTurbulent of neutronicsProperties, default 1)
        const scalar ScNoTurbulent_;

        //- Whether warnIterationLimit() has printed its warning (once per
        //  run)
        bool iterationLimitWarned_ = false;

        //- integralPredictor of fvSolution neutronTransport (default
        //  false), read at every call by the solvers with predictors
        //  (readAccelerationControls())
        bool integralPredictor_ = false;

        //- implicitPredictor of fvSolution neutronTransport (default
        //  false), read at every call by the solvers with predictors
        bool implicitPredictor_ = false;

        //- aitkenAcceleration of fvSolution neutronTransport (default
        //  false), read at every call by the solvers with predictors
        //  (diffusion and SP3 apply it)
        bool aitkenAcceleration_ = false;


    // Protected Member Functions

        //- Fission source [1/m3/s]; FatalError if it was not created
        //  (adjoint)
        volScalarField& neutroSource()
        {
            return *neutroSourcePtr_;
        }

        //- Delayed neutron source [1/m3/s]; FatalError if it was not
        //  created (adjoint)
        volScalarField& delayedNeutroSource()
        {
            return *delayedNeutroSourcePtr_;
        }

        //- In-scatter source of the current group [1/m3/s]; FatalError if
        //  it was not created (SN)
        volScalarField& scatteringSourceExtra()
        {
            return *scatteringSourceExtraPtr_;
        }

        //- Stop with an input error if the cross sections do not store the
        //  scattering fields (isLowMemory true in neutronicsProperties),
        //  which the in-scatter source of diffusion, SP3 and adjoint and
        //  the SP3 total cross section read. Called by the constructors of
        //  these solvers; SN builds the fields when it needs them
        void checkStoredScattering() const;

        //- Warn that externalSourceNeutronics is ignored, if it is true.
        //  Called by the constructors of SP3, SN and adjoint, which have no
        //  external source (diffusion and point kinetics have one)
        void warnExternalSourceIgnored() const;

        //- Set result to the sum over the groups of w[g]*flux_[g],
        //  accumulated in ascending g after result *= 0 (fission source
        //  with w = nuSigmaEff; adjoint: adjointFlux_chiP with
        //  w = chiPrompt, adjointFlux_chiD with w = chiDelayed)
        void weightedFluxSum
        (
            const PtrList<volScalarField>& w,
            volScalarField& result
        ) const;

        //- Fission source neutroSource [1/m3/s], sum over the groups of
        //  nuSigmaEff*flux
        void updateFissionSource();

        //- Delayed neutron source delayedNeutroSource [1/m3/s], sum over
        //  the precursor groups of lambda*prec
        void updateDelayedSource();

        //- In-scatter source scatteringSourceExtra [1/m3/s] of group
        //  energyI from the other groups; with transpose (adjoint) the
        //  transfer cross sections are taken from group energyI to the
        //  other groups
        void updateScatteringSource
        (
            const label energyI,
            const bool transpose = false
        );

        //- With liquid fuel: precursor face flux (the fluid alphaPhi where
        //  the meshes are identical, else the flux of U*alpha; chosen at
        //  the first call) and diffusivity of the liquid-fuel fields
        //  (Schmidt number ScNo of the cross sections, ScNoTurbulent)
        void updateLiquidFuelTransport();

        //- Read integralPredictor, implicitPredictor and aitkenAcceleration
        //  of fvSolution neutronTransport (default false each), in this
        //  order; called by readControls() of diffusion and SP3
        void readAccelerationControls(const dictionary& neutronTransport);

        //- One-group flux oneGroupFlux_ [1/m2/s], sum over the groups of
        //  flux
        void updateOneGroupFlux();

        //- Power density powerDensity_ and secondary power density
        //  secondaryPowerDensity_ [W/m3] from the fluxes: with
        //  q = sum over the groups of sigmaPow*flux, powerDensity =
        //  (1 - fractionToSecondaryPower) q/fuelFraction and
        //  secondaryPowerDensity = fractionToSecondaryPower
        //  q/secondaryPowerVolumeFraction (fractions limited below by
        //  SMALL); returns the total power [W], the volume integral of q
        //  (one reduction over q, equal to power())
        scalar updatePowerDensities();

        //- Scale powerDensity_ and secondaryPowerDensity_ by pTarget_/pTot,
        //  the factor of normalise() for the total power pTot [W], so that
        //  in eigenvalue mode they are those of the normalised fluxes
        void normalisePowerDensities(const scalar pTot);

        //- Update keff_ from the total power pTot [W] and the target power:
        //  keff_ *= pTot/pTarget_, limited to [0.1, 5], stored in
        //  reactorState
        void updateKeff(const scalar pTot);

        //- Operator of group energyI for its solve: with assembleAtSolve()
        //  assembled now by groupOperator(), so that one operator is held
        //  at a time; otherwise a reference to groupMatrices_[energyI],
        //  which the subtraction of the sources copies. The caller sets the
        //  albedo work fields first (setAlbedoFields())
        tmp<fvMatrix<scalar>> groupOperatorForSolve
        (
            const label energyI
        ) const;

        //- Time coefficient of the flux equations of group energyI [s/m]:
        //  (1 - eigenvalueNeutronics_)*IV/discFactor, called in transient
        //  mode only. Its name forms the ddt scheme keys of the group
        tmp<volScalarField> timeCoefficient(const label energyI) const;

        //- First part of correctPhysics(), before the fluxes change: power
        //  at the start of the time step (time-step control; first call of
        //  the step), residual reset, log line "Solving neutronics", XS
        //  update and the controls of fvSolution neutronTransport
        void prepareCorrection();

        //- Second part of correctPhysics(): fluxes, inner iterations, power
        //  densities, keff in eigenvalue mode, power and one-group flux
        void solveCorrection();


        // Steps of correctPhysics()

            //- Read the solver flags of fvSolution neutronTransport;
            //  nothing by default
            virtual void readControls(const dictionary&)
            {}

            //- Fluxes from their moments: flux = fluxStar/discFactor
            virtual void updateFluxes();

            //- Scale fluxStar_ by pTarget_/pTot, for the total power pTot
            //  [W], and set flux = fluxStar/discFactor
            virtual void normalise(const scalar pTot);

            //- Steps before the group operators are assembled: liquid-fuel
            //  transport, fission source, precursors and delayed source,
            //  then in transient mode the flux predictors that
            //  integralPredictor_ and implicitPredictor_ enable
            //  (diffusion and SP3; the adjoint overrides it)
            virtual void beforeIterations();

            //- Integral predictor of the fluxes; nothing by default
            virtual void integralPredictor()
            {}

            //- Implicit predictor of the fluxes; nothing by default
            virtual void implicitPredictor()
            {}

            //- Set the albedo work fields that the albedoSP3 patches of the
            //  unknown of group energyI read while its operator is
            //  assembled and solved: Dalbedo = D of the group
            virtual void setAlbedoFields(const label energyI);

            //- Operator of group energyI: time derivative, leakage and the
            //  implicit in-group terms; its albedoSP3 patches read the
            //  albedo work fields, which the caller sets first
            //  (setAlbedoFields()). Not implemented here (SN)
            virtual tmp<fvMatrix<scalar>> groupOperator
            (
                const label energyI
            ) const;

            //- Whether each group operator is assembled just before its
            //  solve (groupOperatorForSolve()) instead of once per call:
            //  in eigenvalue mode (one inner iteration per call) and on a
            //  non-orthogonal mesh, where the explicit non-orthogonal
            //  correction must follow the flux of the inner iterations
            virtual bool assembleAtSolve() const
            {
                return eigenvalueNeutronics_ || nonOrthogonalMesh_;
            }

            //- Set nonOrthogonalMesh_ from the current mesh
            void updateMeshOrthogonality();

            //- The operators of all groups in groupMatrices_, which the
            //  inner iterations reuse; nothing with assembleAtSolve() (see
            //  groupOperatorForSolve())
            virtual void assembleGroupMatrices();

            //- One inner iteration over the energy groups; neutroResidual
            //  is set to the largest initial residual of the group solves
            virtual void solveGroups(scalar& neutroResidual) = 0;

            //- Solve the precursor equations with the fission source, then
            //  update the delayed neutron source
            virtual void updatePrecursors();

            //- Whether an inner iteration solves the precursors after the
            //  group equations (updatePrecursors()): not in eigenvalue mode,
            //  where the precursors keep the solve of beforeIterations(),
            //  made with the same fission source, keff and fuel transport.
            //  The adjoint, whose only precursor solve is the one of the
            //  iteration, overrides it
            virtual bool precursorsInIterations() const;

            //- Log line "Neutron iteration no:  <n>" and an empty line,
            //  before an inner iteration (the same for the four solvers)
            void printIterationStart(const label neutroIter) const;

            //- Log line "neutroResidual (neutroIter: <n>): <r>" after an
            //  inner iteration (the same for the four solvers)
            void printIterationResidual
            (
                const label neutroIter,
                const scalar neutroResidual
            ) const;

            //- Log line "Final neutroResidual at neutroIter no <n>: <r> -
            //  pow:<P>" after the inner iterations, with the total power
            //  pTot [W] before the normalisation. Diffusion and adjoint
            //  print "power: <P>" before it (scripts of their tutorials
            //  parse both lines)
            virtual void printFinalResidual
            (
                const label neutroIter,
                const scalar neutroResidual,
                const scalar pTot
            ) const;

            //- Warning, the first time in the run, when a call in transient
            //  mode ends its inner iterations with neutroResidual above
            //  neutronIterationResidual (so at maxNeutronIterations): solver,
            //  region, time, iterations neutroIter and residual. Called
            //  after the final residual line (diffusion, SP3, SN)
            void warnIterationLimit
            (
                const label neutroIter,
                const scalar neutroResidual
            );

            //- Adjust the discontinuity factors to the fluxes, in
            //  eigenvalue mode
            virtual void adjustDiscFactors();

            //- Store the power pTot [W] in reactorState: the target power in
            //  eigenvalue mode, the total power of the call in transient
            //  mode
            virtual void writePower(const scalar pTot);

            //- Last step of a call; nothing by default
            virtual void endOfStep()
            {}


public:

    //- Runtime type information
    TypeName("spatialNeutronics");


    // Constructors

        //- Construct from the mesh of the neutronics region and the fields
        //  of the solver
        spatialNeutronics(dynamicFvMesh& mesh, const fieldOptions& opts);

        //- No copy construct
        spatialNeutronics(const spatialNeutronics&) = delete;

        //- No copy assignment
        void operator=(const spatialNeutronics&) = delete;


    //- Destructor
    virtual ~spatialNeutronics() = default;


    // Member Functions

        //- Neutron flux [1/m2/s] per energy group
        virtual const PtrList<volScalarField>& fluxes() const override
        {
            return flux_;
        }

        //- Precursors per total volume, per precursor group
        virtual const PtrList<volScalarField>& precursors() const override
        {
            return precursors_.prec();
        }

        //- Total power [W], volume integral of the sum over the groups of
        //  flux*sigmaPow, with no temporary field and one reduction
        virtual scalar power() const override;

        //- Solve the neutronics of one call (see the class description)
        virtual void correctPhysics() override;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace solvers
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
