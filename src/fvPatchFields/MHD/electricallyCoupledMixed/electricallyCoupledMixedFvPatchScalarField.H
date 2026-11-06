/*--------------------------------------------------------------------------*\
|       ______ ______ _   __    |                                            |
|      / ____// ____// | / /    | foamForNuclear                             |
|     / /_   / /_   /  |/ /     | Website: https://gitlab.com/foamForNuclear |
|    / __/  / __/  / /|  /      |                                            |
|   /_/    /_/    /_/ |_/       |                                            |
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
    Foam::compressible::electricallyCoupledMixedFvPatchScalarField

Description
    Electric-potential condition that couples two regions in electrical
    contact, e.g. a liquid metal (onePhaseMHD) and a conducting wall
    (electricalConduction): continuity of the potential and of the normal
    current density sigma dPot/dn. It is the electrical counterpart of
    compressible::turbulentTemperatureCoupledBaffleMixed: a mixed condition
    whose reference value is the potential of the neighbouring cell across
    the interface, with zero reference gradient and the value fraction
    $$
        f = \frac{\sigma_{nbr}\,\Delta_{nbr}}
                 {\sigma_{nbr}\,\Delta_{nbr} + \sigma\,\Delta}
    $$
    where \sigma is the conductivity on the face and \Delta the inverse of
    the distance from the face to the cell centre (deltaCoeffs), on this
    side and on the neighbour side (nbr). The coupling is explicit: each
    evaluation takes the current cell values of the neighbour region.

    Reference: I. Morozov, Magnetohydrodynamic solver development for liquid
    metal fusion blanket simulation in foamForNuclear, MSc thesis, ETH Zürich,
    2026.

Usage
    Applied to matching patches in both regions, with the name of the
    neighbour electric potential field specified
    \verbatim
    <patchName>
    {
        type                electricallyCoupledMixed;
        Potnbr              Pot;
        value               uniform 0;
    }
    \endverbatim

    By default the neighbour is the one of the patch, which must then be a
    mapped patch (e.g. mappedWall). The neighbour can instead be given in
    the field entry, with the keywords of mappedPatchBase, like OpenFOAM's
    mappedField: the patch then needs not be mapped, or can be mapped to
    another region (e.g. a fluid wall mapped to a thermal wall region for the
    temperature, while the potential couples to an electrical wall region on
    the same mesh):
    \verbatim
    <patchName>
    {
        type                electricallyCoupledMixed;
        Potnbr              Pot;
        sampleRegion        wallE;          // region of the neighbour
        samplePatch         wallE_to_fluid; // patch of the neighbour
        sampleMode          nearestPatchFace; // optional, the default
        value               uniform 0;
    }
    \endverbatim
    Any of the mappedPatchBase keywords sampleRegion, samplePatch,
    sampleMode, sampleWorld, coupleGroup and sampleDatabase selects this own
    sampling. The neighbour patch must coincide with this patch (sampleMode
    nearestPatchFace or nearestPatchFaceAMI): the offset keywords offsetMode,
    offset, offsets and distance are rejected in any field entry. The
    neighbour patch must also use electricallyCoupledMixed for the same pair
    of patches.

    Constructors that need a mapped patch: the one from patch and internal
    field only, which has no entry to read the neighbour from, and the
    others whenever the field entry (or the field copied or mapped) has no
    own sampling.

    Optionally, the neighbour potential that this side receives is relaxed,
    so that the region loop converges in fewer sweeps. Use it on the fluid
    side only, with picardLoopNoFluid and tightPotentialCoupling in both
    regions:
    \verbatim
    <patchName>
    {
        type                electricallyCoupledMixed;
        Potnbr              Pot;
        relaxation          IQN-ILS;    // none (default) or IQN-ILS
        value               uniform 0;
    }
    \endverbatim
    Each sweep of the region loop maps the reference value given to this
    side, x, to the neighbour potential after the neighbour's solve, H(x);
    the residual is r = H(x) - x. Without relaxation x is the latest
    neighbour potential. With it, x is updated once per neighbour solve
    (recognised from the event number of the neighbour field, or, for a
    neighbour in another world, from its values):
    - a relaxation sequence starts with every call of the fluid solver's
      correctPhysics() (the first sweep of each picardLoopNoFluid loop) and
      with every time step; its first update sets x to the neighbour
      potential, as without relaxation, and drops the history of the
      previous sequence (with reuseSteps, IQN-ILS keeps its columns);
    - IQN-ILS (interface quasi-Newton with an inverse-Jacobian least-squares
      model, as in partitioned fluid-structure interaction): x = H(x) + W c,
      with c the least-squares solution of V c = -r. The columns of V and W
      are the differences of r and of H(x) between successive updates,
      newest first: at most maxColumns, and at most half the number of faces
      of the patch; a column whose part independent of the newer ones is
      below filterTolerance of its norm is dropped. For a linear coupling,
      and as long as no column is dropped, it is equivalent to GMRES on the
      exchange through this patch. Each relaxed patch keeps its own columns
      and solves its own least squares, so with several relaxed patches in
      one field the update is block-diagonal and converges more slowly than
      a joint one (on a reduced 3-D duct, 116, 75 and 62 sweeps in steps 2
      to 4 with its two walls on two patches, against 63, 40 and 37 with both
      on one patch): where the mesh allows it, couple a field through one
      patch, which may hold several walls (as splitMeshRegions writes them);
    - updates 2 and 3 use x += initialRelaxation r, and the first difference
      is formed at update 4, from the residuals of updates 3 and 4: the
      first sweep of a sequence also solves the flow, after the last
      potential solve of the fluid, so the second update belongs to another
      map. With reuseSteps, the kept columns give quasi-Newton steps from
      update 2 on; new differences still start at update 4.
    The relaxation state is not written: a restart starts it anew (with
    reuseSteps it also drops the kept columns, so a restarted run agrees
    with an uninterrupted one only within the loop tolerance). At
    convergence (r = 0) x equals the neighbour potential, so the converged
    solution is that of the condition without relaxation (with freeLevel, r
    converges to a uniform value, as without relaxation: see below).
    Optional entries, with their defaults:
    \verbatim
        initialRelaxation   1;      // factor of the updates without history
        maxColumns          50;     // columns kept
        filterTolerance     0.01;   // QR filter of the columns, > 0
    \endverbatim
    IQN-ILS with maxColumns 0, or on a patch of one face, is a constant
    relaxation by initialRelaxation. With relaxation none these entries,
    and freeLevel and reuseSteps below, are not read: a warning names any
    of them that the field entry holds.

    Two more entries, off by default, are meant for large 3-D interfaces
    (e.g. a breeding-blanket cell), where the explicit exchange has many
    slowly converging modes: each mode of the interface potential with
    wavenumber k along the interface contracts by about 1/(1 + sigma k/K)
    per sweep, with sigma the conductivity of the fluid and K the
    conductance per area of the two half cells next to the face in series,
    so all modes much longer than the cells converge slowly, and a 2-D
    interface has many of them:
    \verbatim
        freeLevel           true;   // the potential level is free
        reuseSteps          8;      // IQN-ILS: keep the columns of 8 steps
        maxColumns          200;
    \endverbatim
    - freeLevel: no condition of the two fields fixes the potential (no
      fixedValue, no electrode; detected from fixesValue() of the other
      conditions, so a condition that ties the potential to a fixed level
      through a gradient would be missed), so its level is a free mode:
      H(x + a) = H(x) + a for a uniform a. The current balances of the two
      regions then make sum K |S| r over the patch the same for every x: the
      net current that enters the two regions through their other
      boundaries (e.g. through a zeroGradient outlet, where the current
      density is sigma (U x B).n), printed as "current imbalance". It is
      exact for converged solves, the same face conductances K in the two
      solves of a sweep, and matching faces. It varies a little with x when
      a condition on another patch depends on the interface potential, when
      the conductivities change between the two solves (sigma(T) with the
      energy solved in the later sweeps, or a wall conductivity mapped in
      every sweep), or with nearestPatchFaceAMI and faces that do not match.
      No iteration can remove that part of the residual: at convergence r
      is uniform, r = imbalance/sum K |S|, as in the limit of the unrelaxed
      iteration, whose level drifts by that amount in every sweep. With
      freeLevel the weighted mean of r (weights K |S|) is removed before the
      relaxation and the coupling residual, and every update after the first
      of a sequence keeps the weighted mean of x. Without it, IQN-ILS fits
      that part in its least squares, its changes of x grow erratic, and the
      coupling residual cannot fall below it. freeLevel needs exactly one
      electricallyCoupledMixed patch in each of the two fields (one patch may
      hold several disconnected walls, as after splitMeshRegions), and the
      neighbour in the same world; a fatal error stops the run if a field
      has more than one coupled patch or a condition that fixes a value. It
      also needs the fluid and the walls to form one connected conductor
      (each wall touches the same connected fluid), which is not checked: if
      the patch holds the walls of separate conductors, one weighted mean is
      removed for all of them, so each conductor keeps part of its own
      imbalance (the coupling residual stalls, as without freeLevel) and the
      levels of the conductors can drift against each other. Do not set
      freeLevel then.
    - reuseSteps: the columns of the last reuseSteps sequences (time steps)
      are kept for the next ones, within maxColumns (the oldest go first).
      The potential equations are linear in the potential, and their
      matrices do not change from step to step while the conductivities and
      the mesh do not, so the secant information stays valid and the
      columns gather the slowly converging modes over the steps (with
      sigma(T) or a moving mesh old columns are approximate: the convergence
      slows, the converged solution is the same). Set freeLevel with it when
      the level is free: the residual differences cannot see the level, and
      columns of earlier steps make it drift (a warning says so, for a
      neighbour in the same world). The cost of an update grows with the
      square of the number of columns: the QR of the columns is rebuilt at
      every update, with one global reduction per inner product, about n^2/2
      for n columns (on a 3-D blanket cell on 4 ranks, about a third more CPU
      at 200 columns; more on many ranks).

    Each update prints the residual and the change of x: their largest
    magnitudes relative to the range of x on the patch (at least 1e-3 of the
    range of the potential in the region, for a nearly uniform interface
    potential). The coupling residual is the larger of the two, from the
    fourth update of a sequence on, the first with secant information
    (GREAT at updates 1 to 3): before it, the change is that of a
    fixed-point step, which understates the error by about
    1/(1 - contraction factor). It is measured at the start of a sweep, so
    the loop sees it one sweep late, and it can be smaller than the actual
    interface error: set maxResidual tighter than the accuracy wanted. It
    levels off at about the tolerance of the potential solves, so keep
    maxResidual about 10 times above the tolerances of the potential
    solvers.
    Without secant information (maxColumns 0, a patch of one face, or a
    dropped column) it is the residual of the fixed-point step. With
    freeLevel, the residual is measured without its weighted mean, and the
    change keeps the level. With tightPotentialCoupling, the residual that
    onePhaseMHD gives to picardLoopNoFluid is the larger of the coupling
    residual and the initial residual of its potential solve. The loop stops
    when all the residuals of its regions are below maxResidual (also the
    potential residual of an electricalConduction wall with
    tightPotentialCoupling, and the energy residuals), which takes at least 4
    sweeps per call of the loop (if maxIterations allows them).
    Only onePhaseMHD restarts the relaxation sequences and uses the coupling
    residual: relax the fluid side. picardLoop solves the flow in every
    sweep, so the relaxation starts anew in every sweep and has no effect
    there.

Notes
    - The conductivities are the fields named "sigma" of the two regions
      (sigmaModel of onePhaseMHD and electricalConduction)
    - On the fluid side the normal current density is sigma dPot/dn only at
      a no-slip wall, where U x B0 = 0

SourceFiles
    electricallyCoupledMixedFvPatchScalarField.C

\mainauthor
    Igor Morozov <igor.morozov@epfl.ch; igoryau@gmail.com>, EPFL (Switzerland);
    Giovanni Nervi <giovanni.nervi@epfl.ch>, EPFL (Switzerland)

\contribution
    Carlo Fiorina <carlo.fiorina@tamu.edu>, Texas A&M University (USA), 2026:
    the neighbour from the field entry, the relaxation of the neighbour
    potential and the coupling residual

\*---------------------------------------------------------------------------*/

#ifndef electricallyCoupledMixedFvPatchScalarField_H
#define electricallyCoupledMixedFvPatchScalarField_H

#include "mixedFvPatchFields.H"
#include "mappedPatchBase.H"
#include "mappedPatchFieldBase.H"
#include "scalarField.H"
#include "volFieldsFwd.H"
#include "Enum.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace compressible
{

/*---------------------------------------------------------------------------*\
   Class electricallyCoupledMixedFvPatchScalarField Declaration
\*---------------------------------------------------------------------------*/

// Note: mappedPatchBase must precede mappedPatchFieldBase<scalar>, whose
// constructors may bind (and use) a reference to this mappedPatchBase
class electricallyCoupledMixedFvPatchScalarField
:
    public mixedFvPatchScalarField,
    public mappedPatchBase,
    public mappedPatchFieldBase<scalar>
{
public:

    // Public Data Types

        //- Relaxation of the neighbour potential that this side receives
        enum class relaxationType
        {
            none,       //!< the neighbour potential itself (default)
            IQNILS      //!< interface quasi-Newton, least-squares (IQN-ILS)
        };

        //- Names of the relaxation types (keyword relaxation)
        static const Enum<relaxationType> relaxationTypeNames_;


private:

    // Private Data

        //- Name of field on the neighbour region
        const word PotnbrName_;

        //- True if the neighbour is read from the field entry (own
        //  mappedPatchBase), false if it is the one of the mapped patch
        const bool ownSampling_;


        // Relaxation of the neighbour potential (keyword relaxation).
        // The state is neither written nor read: a restart starts it anew

            //- Relaxation of the neighbour potential
            relaxationType relaxation_ = relaxationType::none;

            //- Relaxation factor of the updates without history: updates 2
            //  and 3 of a sequence, and updates without columns (keyword
            //  initialRelaxation)
            scalar initialRelaxation_ = 1;

            //- IQN-ILS: largest number of columns kept (keyword maxColumns);
            //  at most half the number of faces of the patch are used
            label maxColumns_ = 50;

            //- IQN-ILS: a column is dropped if the part of it that is
            //  independent of the newer columns is smaller than this
            //  fraction of its norm (keyword filterTolerance)
            scalar filterTolerance_ = 0.01;

            //- IQN-ILS: number of previous sequences (time steps) whose
            //  columns are kept for the next ones (keyword reuseSteps); 0
            //  clears the columns at every new sequence
            label reuseSteps_ = 0;

            //- No condition fixes the potential, whose level is then a free
            //  mode (keyword freeLevel): the weighted mean of the residual
            //  (the current imbalance) is left out of the relaxation and of
            //  the coupling residual, and the updates keep the level of x
            bool freeLevel_ = false;

            //- Relaxed neighbour potential: the reference value of this side
            scalarField relaxedPot_;

            //- Residual (neighbour potential minus relaxed potential) of the
            //  last update, if hasPrevResidual_
            scalarField prevResidual_;

            //- True if prevResidual_ is the residual of an update that can
            //  start secant information (update 3 or later of the sequence)
            bool hasPrevResidual_ = false;

            //- Time index of the last update, -1 if a new sequence starts
            label timeIndex_ = -1;

            //- Event number of the neighbour field at the last update (for
            //  a neighbour in the same world)
            label nbrEventNo_ = -1;

            //- Neighbour potential at the last update
            scalarField prevNbrPot_;

            //- IQN-ILS: differences of the residual between successive
            //  updates of the sequence, newest first
            List<scalarField> dResiduals_;

            //- IQN-ILS: differences of the neighbour potential, matching
            //  dResiduals_
            List<scalarField> dNbrPots_;

            //- IQN-ILS with reuseSteps: number of the sequence in which each
            //  column was formed, matching dResiduals_
            labelList colSequences_;

            //- IQN-ILS with reuseSteps: number of the current sequence since
            //  the last full reset
            label sequenceNo_ = 0;

            //- True once freeLevel and reuseSteps have been checked against
            //  the conditions of this field and of the neighbour field
            bool levelChecked_ = false;

            //- Number of updates in the current sequence
            label nUpdates_ = 0;

            //- Coupling residual of the last update: the largest change of
            //  the relaxed potential, or the largest residual if larger,
            //  relative to the range of the relaxed potential on the patch
            //  (at least 1e-3 of the range in the region). GREAT at updates
            //  1 to 3 of a sequence, and before the first update
            scalar couplingResidual_ = 0;

            //- True once the warning on relaxation on both sides is printed
            bool warnedBothSides_ = false;


    // Private Member Functions

        //- True if the field entry holds sampling keywords. Fatal error if
        //  it holds offset keywords, which own sampling does not support
        static bool hasSamplingEntries(const dictionary& dict);

        //- The sampling entries of the field entry, or an empty dictionary
        static const dictionary& samplingDict(const dictionary& dict);

        //- The sample mode of the field entry, nearestPatchFace by default
        static mappedPatchBase::sampleMode sampleModeOrDefault
        (
            const dictionary& dict
        );

        //- Read and check the relaxation entries of the field entry. Without
        //  relaxation, warn about the relaxation entries it holds
        void readRelaxation(const dictionary& dict);

        //- Copy the relaxation settings of another condition; the state
        //  starts anew
        void copyRelaxation
        (
            const electricallyCoupledMixedFvPatchScalarField& ptf
        );

        //- Forget the relaxation state: the next update starts anew
        void resetRelaxation();

        //- Name of the first condition of the field, other than
        //  electricallyCoupledMixed, that fixes a value (the potential
        //  level); empty if none
        static word levelFixingPatch(const volScalarField& fld);

        //- Number of electricallyCoupledMixed conditions of the field
        static label nCoupledPatches(const volScalarField& fld);

        //- Check freeLevel and reuseSteps against the conditions of this
        //  field and of the neighbour field (once, at the first update)
        void checkLevel(const fvMesh& nbrMesh);

        //- IQN-ILS update of the relaxed potential from the residual and
        //  the neighbour potential; nCols returns the columns used
        tmp<scalarField> IQNILSUpdate
        (
            const scalarField& residual,
            const scalarField& nbrPot,
            label& nCols
        );

        //- The relaxed neighbour potential, updated when the neighbour has
        //  changed since the last update (it has solved in between, or a
        //  new sequence has started). nbrEventNo is the event number of
        //  the neighbour field, or -1 if it cannot be looked up;
        //  levelWeights the face conductances K |S| of the exchange (used
        //  with freeLevel only)
        const scalarField& relaxedNbrPot
        (
            const scalarField& nbrPot,
            const label nbrEventNo,
            const scalarField& levelWeights
        );


public:

    //- Runtime type information
    TypeName("electricallyCoupledMixed");


    // Constructors

        //- Construct from patch and internal field. The patch must be a
        //  mapped patch: there is no entry to read own sampling from
        electricallyCoupledMixedFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Construct from patch, internal field and dictionary. The patch
        //  must be a mapped patch unless the dictionary has sampling entries
        electricallyCoupledMixedFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const dictionary&
        );

        //- Construct by mapping given
        //  electricallyCoupledMixedFvPatchScalarField onto a
        //  new patch. The new patch must be a mapped patch unless the
        //  given field has own sampling
        electricallyCoupledMixedFvPatchScalarField
        (
            const electricallyCoupledMixedFvPatchScalarField&,
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- Construct as copy setting internal field reference. The patch
        //  must be a mapped patch unless the given field has own sampling
        electricallyCoupledMixedFvPatchScalarField
        (
            const electricallyCoupledMixedFvPatchScalarField&,
            const DimensionedField<scalar, volMesh>&
        );

        //- No copy without an internal field
        electricallyCoupledMixedFvPatchScalarField
        (
            const electricallyCoupledMixedFvPatchScalarField&
        ) = delete;

        //- Clone with an internal field reference
        virtual tmp<fvPatchField<scalar>> clone
        (
            const DimensionedField<scalar, volMesh>& iF
        ) const
        {
            return fvPatchField<scalar>::Clone(*this, iF);
        }


    // Member Functions

        // Mapping functions

            //- Map (and resize as needed) from self given a mapping object
            virtual void autoMap
            (
                const fvPatchFieldMapper&
            );

            //- Reverse map the given fvPatchField onto this fvPatchField
            virtual void rmap
            (
                const fvPatchField<scalar>&,
                const labelList&
            );


        //- Update the coefficients associated with the patch field
        virtual void updateCoeffs();

        //- Electrical conductivity of this region on the patch faces: the
        //  boundary values of the field sigma
        virtual tmp<scalarField> sigma() const;

        //- True if the neighbour is given in the field entry
        bool ownSampling() const noexcept
        {
            return ownSampling_;
        }

        //- True if the neighbour potential is relaxed
        bool relaxed() const noexcept
        {
            return relaxation_ != relaxationType::none;
        }

        //- Number of updates of the relaxed potential in the current
        //  sequence
        label nUpdates() const noexcept
        {
            return nUpdates_;
        }

        //- Start a new relaxation sequence at the next update (called by
        //  the fluid solver at the start of each region loop). With
        //  reuseSteps the IQN-ILS columns are kept
        void restartRelaxation();

        //- Coupling residual of the last update of the relaxed neighbour
        //  potential: the largest change of the relaxed potential, or the
        //  largest residual if larger, relative to the range of the relaxed
        //  potential on the patch (at least 1e-3 of the range in the
        //  region). GREAT at updates 1 to 3 of a sequence (no secant
        //  information yet) and before the first update; zero without
        //  relaxation
        scalar couplingResidual() const noexcept
        {
            return couplingResidual_;
        }


        //- Write
        virtual void write(Ostream& os) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace compressible
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
