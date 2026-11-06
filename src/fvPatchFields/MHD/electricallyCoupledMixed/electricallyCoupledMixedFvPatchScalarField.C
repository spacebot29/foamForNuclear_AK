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

\*---------------------------------------------------------------------------*/

#include "electricallyCoupledMixedFvPatchScalarField.H"
#include "addToRunTimeSelectionTable.H"
#include "fvPatchFieldMapper.H"
#include "volFields.H"
#include "mappedPatchBase.H"
#include "scalarMatrices.H"
#include "FlatOutput.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace compressible
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

const Enum
<
    electricallyCoupledMixedFvPatchScalarField::relaxationType
>
electricallyCoupledMixedFvPatchScalarField::relaxationTypeNames_
({
    { relaxationType::none, "none" },
    { relaxationType::IQNILS, "IQN-ILS" },
});


// * * * * * * * * * * * * * * * Local Functions * * * * * * * * * * * * * * //

namespace
{

//- Largest magnitude over all processors, zero for an empty field
Foam::scalar gMaxMag(const Foam::scalarField& f)
{
    return Foam::returnReduce
    (
        f.empty() ? Foam::scalar(0) : Foam::max(Foam::mag(f)),
        Foam::maxOp<Foam::scalar>()
    );
}

} // End anonymous namespace


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

bool electricallyCoupledMixedFvPatchScalarField::hasSamplingEntries
(
    const dictionary& dict
)
{
    // The mappedPatchBase constructor used for own sampling assumes a
    // collocated neighbour and would ignore these entries
    for (const word key : {"offsetMode", "offset", "offsets", "distance"})
    {
        if (dict.found(key))
        {
            FatalIOErrorInFunction(dict)
                << "Entry '" << key << "' is not supported: the neighbour"
                << " patch, from the mapped patch or from sampling entries in"
                << " the field entry, must coincide with this patch"
                << " (sampleMode "
                << mappedPatchBase::sampleModeNames_
                   [
                       mappedPatchBase::NEARESTPATCHFACE
                   ]
                << " or "
                << mappedPatchBase::sampleModeNames_
                   [
                       mappedPatchBase::NEARESTPATCHFACEAMI
                   ]
                << ", no offset). Remove offsetMode, offset, offsets and"
                << " distance from the field entry."
                << exit(FatalIOError);
        }
    }

    return
    (
        dict.found("sampleRegion")
     || dict.found("samplePatch")
     || dict.found("sampleMode")
     || dict.found("sampleWorld")
     || dict.found("coupleGroup")
     || dict.found("sampleDatabase")
    );
}


const dictionary& electricallyCoupledMixedFvPatchScalarField::samplingDict
(
    const dictionary& dict
)
{
    return hasSamplingEntries(dict) ? dict : dictionary::null;
}


mappedPatchBase::sampleMode
electricallyCoupledMixedFvPatchScalarField::sampleModeOrDefault
(
    const dictionary& dict
)
{
    return mappedPatchBase::sampleModeNames_.getOrDefault
    (
        "sampleMode",
        dict,
        mappedPatchBase::NEARESTPATCHFACE
    );
}


void electricallyCoupledMixedFvPatchScalarField::readRelaxation
(
    const dictionary& dict
)
{
    relaxation_ = relaxationTypeNames_.getOrDefault
    (
        "relaxation",
        dict,
        relaxationType::none
    );

    if (relaxation_ == relaxationType::none)
    {
        // The entries of the relaxation are not read without it: name those
        // present, which would otherwise be taken as in use
        wordList unread;

        for
        (
            const word key
          : {
                "initialRelaxation", "maxColumns", "filterTolerance",
                "reuseSteps", "freeLevel"
            }
        )
        {
            if (dict.found(key))
            {
                unread.append(key);
            }
        }

        if (!unread.empty())
        {
            WarningInFunction
                << "Patch " << patch().name() << " of field "
                << internalField().name() << " has no relaxation (relaxation "
                << relaxationTypeNames_[relaxationType::none]
                << "): its entries " << flatOutput(unread)
                << " are read only with relaxation "
                << relaxationTypeNames_[relaxationType::IQNILS]
                << ", and are ignored." << endl;
        }

        return;
    }

    initialRelaxation_ = dict.getOrDefault<scalar>("initialRelaxation", 1);
    maxColumns_ = dict.getOrDefault<label>("maxColumns", 50);
    filterTolerance_ = dict.getOrDefault<scalar>("filterTolerance", 0.01);
    reuseSteps_ = dict.getOrDefault<label>("reuseSteps", 0);
    freeLevel_ = dict.getOrDefault<bool>("freeLevel", false);

    if (initialRelaxation_ <= 0)
    {
        FatalIOErrorInFunction(dict)
            << "initialRelaxation of patch " << patch().name() << " of field "
            << internalField().name() << " must be positive, not "
            << initialRelaxation_ << exit(FatalIOError);
    }

    if
    (
        maxColumns_ < 0 || filterTolerance_ <= 0 || filterTolerance_ >= 1
     || reuseSteps_ < 0
    )
    {
        FatalIOErrorInFunction(dict)
            << "The IQN-ILS entries of patch " << patch().name()
            << " of field " << internalField().name() << " must satisfy"
            << " maxColumns >= 0, 0 < filterTolerance < 1 and"
            << " reuseSteps >= 0, not " << maxColumns_ << ", "
            << filterTolerance_ << " and " << reuseSteps_
            << exit(FatalIOError);
    }

    resetRelaxation();
}


void electricallyCoupledMixedFvPatchScalarField::copyRelaxation
(
    const electricallyCoupledMixedFvPatchScalarField& ptf
)
{
    relaxation_ = ptf.relaxation_;
    initialRelaxation_ = ptf.initialRelaxation_;
    maxColumns_ = ptf.maxColumns_;
    filterTolerance_ = ptf.filterTolerance_;
    reuseSteps_ = ptf.reuseSteps_;
    freeLevel_ = ptf.freeLevel_;
    resetRelaxation();
}


void electricallyCoupledMixedFvPatchScalarField::resetRelaxation()
{
    relaxedPot_.clear();
    prevResidual_.clear();
    hasPrevResidual_ = false;
    timeIndex_ = -1;
    nbrEventNo_ = -1;
    prevNbrPot_.clear();
    dResiduals_.clear();
    dNbrPots_.clear();
    colSequences_.clear();
    sequenceNo_ = 0;
    nUpdates_ = 0;

    // Not converged until measured
    couplingResidual_ = relaxed() ? GREAT : 0;
}


label electricallyCoupledMixedFvPatchScalarField::nCoupledPatches
(
    const volScalarField& fld
)
{
    label n = 0;

    for (const fvPatchScalarField& pf : fld.boundaryField())
    {
        if (isA<electricallyCoupledMixedFvPatchScalarField>(pf))
        {
            ++n;
        }
    }

    return n;
}


word electricallyCoupledMixedFvPatchScalarField::levelFixingPatch
(
    const volScalarField& fld
)
{
    // The patch types are the same on all processors (processor patches do
    // not fix a value)
    for (const fvPatchScalarField& pf : fld.boundaryField())
    {
        if
        (
            pf.fixesValue()
         && !isA<electricallyCoupledMixedFvPatchScalarField>(pf)
        )
        {
            return pf.patch().name();
        }
    }

    return word::null;
}


void electricallyCoupledMixedFvPatchScalarField::checkLevel
(
    const fvMesh& nbrMesh
)
{
    const fvMesh& mesh = patch().boundaryMesh().mesh();
    const volScalarField& ownFld =
        mesh.lookupObject<volScalarField>(internalField().name());
    const volScalarField& nbrFld =
        nbrMesh.lookupObject<volScalarField>(PotnbrName_);

    const word ownFixing(levelFixingPatch(ownFld));
    const word nbrFixing(levelFixingPatch(nbrFld));
    const bool fixed =
        returnReduceOr(!ownFixing.empty() || !nbrFixing.empty());

    if (freeLevel_ && fixed)
    {
        FatalErrorInFunction
            << "Patch " << patch().name() << " of field "
            << internalField().name() << " in region " << mesh.name()
            << " sets freeLevel, but patch "
            << (ownFixing.empty() ? nbrFixing : ownFixing) << " of "
            << (ownFixing.empty() ? nbrMesh.name() : mesh.name())
            << " fixes a value of the potential, so its level is not free."
            << " Remove freeLevel." << exit(FatalError);
    }

    // The current imbalance belongs to the whole interface: the weighted sum
    // of the residual is the same for every x only if this pair of patches
    // is the only coupling of both fields
    const label nOwn = nCoupledPatches(ownFld);
    const label nNbr = nCoupledPatches(nbrFld);

    if (freeLevel_ && (nOwn > 1 || nNbr > 1))
    {
        FatalErrorInFunction
            << "Patch " << patch().name() << " of field "
            << internalField().name() << " in region " << mesh.name()
            << " sets freeLevel, but " << internalField().name() << " in "
            << mesh.name() << " has " << nOwn << " and " << PotnbrName_
            << " in " << nbrMesh.name() << " has " << nNbr
            << " electricallyCoupledMixed patches. freeLevel needs one"
            << " coupled patch on each side (one patch may hold several"
            << " walls, as in a mesh split by splitMeshRegions), the fluid and"
            << " the walls forming one connected conductor. Merge the patches"
            << " or remove freeLevel." << exit(FatalError);
    }

    if (reuseSteps_ > 0 && !freeLevel_ && !fixed)
    {
        WarningInFunction
            << "Patch " << patch().name() << " of field "
            << internalField().name() << " in region " << mesh.name()
            << " keeps IQN-ILS columns of earlier time steps (reuseSteps)"
            << " while no condition fixes the potential level: the level can"
            << " drift. Set freeLevel true (one coupled patch per field), or"
            << " reuseSteps 0." << endl;
    }

    Info<< internalField().name() << " coupling " << mesh.name() << ':'
        << patch().name() << ':';
    if (reuseSteps_ > 0)
    {
        Info<< " IQN-ILS keeps the columns of " << reuseSteps_
            << " earlier sequences" << (freeLevel_ ? ";" : "");
    }
    if (freeLevel_)
    {
        Info<< " free potential level (no fixed value in " << mesh.name()
            << " or " << nbrMesh.name() << "): the current imbalance is"
            << " left out of the relaxation and of the coupling residual";
    }
    Info<< endl;

    levelChecked_ = true;
}


tmp<scalarField> electricallyCoupledMixedFvPatchScalarField::IQNILSUpdate
(
    const scalarField& residual,
    const scalarField& nbrPot,
    label& nCols
)
{
    // At most half the number of faces: the least-squares problem stays
    // overdetermined, and cannot fit solver noise exactly
    const label maxCols = min
    (
        maxColumns_,
        returnReduce(residual.size(), sumOp<label>())/2
    );

    // New column, first: the change of the residual and of the neighbour
    // potential since the previous update (secant information). The oldest
    // columns go beyond maxCols
    if (hasPrevResidual_ && maxCols > 0)
    {
        const label n = min(dResiduals_.size() + 1, maxCols);

        List<scalarField> dRes(n);
        List<scalarField> dNbr(n);
        labelList seqs(n);

        dRes[0] = residual - prevResidual_;
        dNbr[0] = nbrPot - prevNbrPot_;
        seqs[0] = sequenceNo_;

        for (label coli = 1; coli < n; ++coli)
        {
            dRes[coli].transfer(dResiduals_[coli - 1]);
            dNbr[coli].transfer(dNbrPots_[coli - 1]);
            seqs[coli] = colSequences_[coli - 1];
        }

        dResiduals_.transfer(dRes);
        dNbrPots_.transfer(dNbr);
        colSequences_.transfer(seqs);
    }

    // QR decomposition V = Q R of the residual differences (newest column
    // first) by modified Gram-Schmidt. A column whose part independent of
    // the newer columns is below filterTolerance of its norm is dropped.
    // For a candidate column, R(0 .. nKept-1, nKept) is overwritten before
    // it is read, so a dropped candidate leaves nothing behind
    const label nAll = dResiduals_.size();

    List<scalarField> Q(nAll);
    scalarSquareMatrix R(max(nAll, 1), Zero);
    labelList kept(nAll);
    label nKept = 0;

    for (label coli = 0; coli < nAll; ++coli)
    {
        scalarField v(dResiduals_[coli]);
        const scalar norm0 = sqrt(gSum(sqr(v)));

        for (label i = 0; i < nKept; ++i)
        {
            R(i, nKept) = gSum(Q[i]*v);
            v -= R(i, nKept)*Q[i];
        }

        const scalar norm = sqrt(gSum(sqr(v)));

        if (norm0 > VSMALL && norm > filterTolerance_*norm0)
        {
            R(nKept, nKept) = norm;
            Q[nKept] = v/norm;
            kept[nKept] = coli;
            ++nKept;
        }
    }

    // Drop the filtered columns for good
    if (nKept < nAll)
    {
        List<scalarField> dRes(nKept);
        List<scalarField> dNbr(nKept);
        labelList seqs(nKept);

        for (label i = 0; i < nKept; ++i)
        {
            dRes[i].transfer(dResiduals_[kept[i]]);
            dNbr[i].transfer(dNbrPots_[kept[i]]);
            seqs[i] = colSequences_[kept[i]];
        }

        dResiduals_.transfer(dRes);
        dNbrPots_.transfer(dNbr);
        colSequences_.transfer(seqs);
    }

    nCols = nKept;

    if (nKept == 0)
    {
        // No secant information: relaxation by the initial factor
        return relaxedPot_ + initialRelaxation_*residual;
    }

    // Least squares: c = argmin |V c + r|, i.e. R c = -Q^T r
    scalarList c(nKept, Zero);

    for (label i = 0; i < nKept; ++i)
    {
        c[i] = -gSum(Q[i]*residual);
    }

    for (label i = nKept - 1; i >= 0; --i)
    {
        for (label j = i + 1; j < nKept; ++j)
        {
            c[i] -= R(i, j)*c[j];
        }
        c[i] /= R(i, i);
    }

    // Quasi-Newton update: the neighbour potential plus W c, with W the
    // neighbour potential differences of the kept columns
    tmp<scalarField> tnewPot(new scalarField(nbrPot));
    scalarField& newPot = tnewPot.ref();

    for (label i = 0; i < nKept; ++i)
    {
        newPot += c[i]*dNbrPots_[i];
    }

    return tnewPot;
}


const scalarField& electricallyCoupledMixedFvPatchScalarField::relaxedNbrPot
(
    const scalarField& nbrPot,
    const label nbrEventNo,
    const scalarField& levelWeights
)
{
    const label timeIndex = this->db().time().timeIndex();

    // A new sequence: a new time step, a restart requested by the fluid
    // solver (restartRelaxation()), or no state to continue from (first
    // update, or the patch was mapped)
    bool newSequence =
    (
        timeIndex != timeIndex_
     || relaxedPot_.size() != nbrPot.size()
    );
    reduce(newSequence, orOp<bool>());

    // Has the neighbour solved since the last update? updateCoeffs() runs at
    // every assembly of the potential equation and every boundary update,
    // and the relaxation must advance once per neighbour state
    bool newNbrState = newSequence;

    if (!newNbrState)
    {
        if (nbrEventNo >= 0)
        {
            // Any solve of the neighbour potential updates its event number
            newNbrState = (nbrEventNo != nbrEventNo_);
        }
        else
        {
            forAll(nbrPot, facei)
            {
                if (nbrPot[facei] != prevNbrPot_[facei])
                {
                    newNbrState = true;
                    break;
                }
            }
        }
        reduce(newNbrState, orOp<bool>());
    }

    if (!newNbrState)
    {
        return relaxedPot_;
    }

    timeIndex_ = timeIndex;
    nbrEventNo_ = nbrEventNo;

    const string coupling
    (
        internalField().name() + " coupling "
      + patch().boundaryMesh().mesh().name() + ':' + patch().name()
    );

    if (newSequence)
    {
        // First update of a sequence: the neighbour potential itself, as
        // without relaxation. The flow has changed, so the secant
        // information of the previous sequence is dropped (with reuseSteps
        // the columns are kept, below)
        relaxedPot_ = nbrPot;
        prevNbrPot_ = nbrPot;
        hasPrevResidual_ = false;
        prevResidual_.clear();
        nUpdates_ = 1;
        couplingResidual_ = GREAT;

        if (reuseSteps_ > 0)
        {
            // Keep the columns of the last reuseSteps sequences: the
            // potential equations are linear in the potential, so the
            // secant information of earlier sequences stays valid while the
            // conductivities and the mesh do not change
            ++sequenceNo_;

            // Columns of another face count (cannot happen without a mesh
            // change, which resets the state) are all dropped, on all ranks
            bool sameSize = true;
            for (const scalarField& col : dResiduals_)
            {
                sameSize = sameSize && (col.size() == nbrPot.size());
            }
            reduce(sameSize, andOp<bool>());

            label nKeep = 0;
            forAll(dResiduals_, coli)
            {
                if
                (
                    sameSize
                 && colSequences_[coli] >= sequenceNo_ - reuseSteps_
                )
                {
                    if (nKeep != coli)
                    {
                        dResiduals_[nKeep].transfer(dResiduals_[coli]);
                        dNbrPots_[nKeep].transfer(dNbrPots_[coli]);
                        colSequences_[nKeep] = colSequences_[coli];
                    }
                    ++nKeep;
                }
            }
            dResiduals_.resize(nKeep);
            dNbrPots_.resize(nKeep);
            colSequences_.resize(nKeep);
        }
        else
        {
            dResiduals_.clear();
            dNbrPots_.clear();
            colSequences_.clear();
        }

        Info<< coupling.c_str() << ": update 1 (new sequence)" << endl;

        return relaxedPot_;
    }

    ++nUpdates_;

    // Residual of the fixed-point iteration: the neighbour's response to the
    // last relaxed potential, minus that potential
    scalarField residual(nbrPot - relaxedPot_);

    // freeLevel: no condition fixes the potential, so H(x + a) = H(x) + a
    // for a uniform a, and the current balances of the two regions make the
    // weighted sum of the residual with the face conductances of the
    // exchange, sum K |S| r, the same for every x: the net current that
    // enters the two regions through their other boundaries (e.g. a
    // zeroGradient outlet, where the current density is sigma (U x B).n).
    // No iteration can remove that part of the residual (r converges to a
    // uniform value): it is left out of the relaxation and of the coupling
    // residual
    scalar imbalance = 0;
    scalar sumWeights = 0;

    if (freeLevel_)
    {
        sumWeights = gSum(levelWeights);

        if (sumWeights <= VSMALL)
        {
            FatalErrorInFunction
                << "Patch " << patch().name() << " of field "
                << internalField().name() << " sets freeLevel, but the"
                << " conductances of the exchange sum to " << sumWeights
                << " (zero conductivity on one side of the interface)."
                << " Remove freeLevel." << exit(FatalError);
        }

        imbalance = gSum(levelWeights*residual);
        residual -= imbalance/sumWeights;
    }

    label nCols = 0;
    tmp<scalarField> tnewPot(IQNILSUpdate(residual, nbrPot, nCols));

    // freeLevel: the update keeps the level (the weighted mean) of x. The
    // residual differences cannot see the level, so IQN-ILS would otherwise
    // move it at random (with many columns by far more than the range of
    // the potential)
    if (freeLevel_)
    {
        tnewPot.ref() -=
            gSum(levelWeights*(tnewPot() - relaxedPot_))/sumWeights;
    }

    const scalar maxChange = gMaxMag(tnewPot() - relaxedPot_);
    const scalar maxResidual = gMaxMag(residual);

    relaxedPot_ = tnewPot;
    prevResidual_ = residual;
    prevNbrPot_ = nbrPot;

    // The second update responds to the first sweep of the sequence, in
    // which picardLoopNoFluid also solves the flow, after the last potential
    // solve of the fluid: its residual belongs to another map than those of
    // the later sweeps (potentials only), and it does not see the last flow
    // correction. So the secant information (the IQN-ILS columns) starts
    // from the residual of the third update
    hasPrevResidual_ = (nUpdates_ >= 3);

    // Potential range: the range of the relaxed potential on the patch, at
    // least 1e-3 of the range of the potential in the region, so that it
    // does not vanish where the interface potential is uniform
    const scalar range = max
    (
        max
        (
            gMinMax(relaxedPot_).span(),
            1e-3*gMinMax(this->primitiveField()).span()
        ),
        VSMALL
    );

    // Coupling residual from the fourth update, the first one with secant
    // information. Before it, the change is that of a fixed-point step with
    // the initial factor, which understates the error by about
    // 1/(1 - contraction factor), e.g. 30 times for 0.97 per sweep
    couplingResidual_ =
    (
        nUpdates_ >= 4
      ? max(maxChange, maxResidual)/range
      : GREAT
    );

    Info<< coupling.c_str() << ": update " << nUpdates_
        << ", columns " << nCols
        << ", residual " << maxResidual/range
        << ", change " << maxChange/range;
    if (nUpdates_ >= 4)
    {
        Info<< ", coupling residual " << couplingResidual_;
    }
    if (freeLevel_)
    {
        Info<< ", current imbalance " << imbalance << " A";
    }
    Info<< endl;

    return relaxedPot_;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

electricallyCoupledMixedFvPatchScalarField::
electricallyCoupledMixedFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    mixedFvPatchScalarField(p, iF),
    mappedPatchBase(p.patch()),
    mappedPatchFieldBase<scalar>
    (
        mappedPatchFieldBase<scalar>::mapper(p, iF),
        *this
    ),
    PotnbrName_("undefined-Tnbr"),
    ownSampling_(false)
{
    this->refValue() = Zero;
    this->refGrad() = Zero;
    this->valueFraction() = 1.0;
}


electricallyCoupledMixedFvPatchScalarField::
electricallyCoupledMixedFvPatchScalarField
(
    const electricallyCoupledMixedFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    mixedFvPatchScalarField(ptf, p, iF, mapper),
    mappedPatchBase(p.patch(), ptf),
    mappedPatchFieldBase<scalar>
    (
        ptf.ownSampling_
      ? static_cast<const mappedPatchBase&>(*this)
      : mappedPatchFieldBase<scalar>::mapper(p, iF),
        *this,
        ptf
    ),
    PotnbrName_(ptf.PotnbrName_),
    ownSampling_(ptf.ownSampling_)
{
    copyRelaxation(ptf);
}


electricallyCoupledMixedFvPatchScalarField::
electricallyCoupledMixedFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    mixedFvPatchScalarField(p, iF),
    // Own sampling data only if the entry gives them, else unused defaults
    mappedPatchBase(p.patch(), sampleModeOrDefault(dict), samplingDict(dict)),
    mappedPatchFieldBase<scalar>
    (
        hasSamplingEntries(dict)
      ? static_cast<const mappedPatchBase&>(*this)
      : mappedPatchFieldBase<scalar>::mapper(p, iF),
        *this,
        dict
    ),
    PotnbrName_(dict.get<word>("Potnbr")),
    ownSampling_(hasSamplingEntries(dict))
{
    // Non-collocated sample modes are rejected by the mappedPatchBase
    // constructor above (only nearestPatchFace and nearestPatchFaceAMI)

    if (!ownSampling_ && !isA<mappedPatchBase>(this->patch().patch()))
    {
        FatalErrorInFunction
            << "Patch " << p.name() << " of field " << internalField().name()
            << " in file " << internalField().objectPath()
            << " is of type " << p.patch().type() << ", not a mapped patch ("
            << mappedPatchBase::typeName << ", e.g. mappedWall)." << nl
            << "    Use a mapped patch, or give the neighbour in the field"
            << " entry (sampleRegion, samplePatch)."
            << exit(FatalError);
    }

    // Optional relaxation of the neighbour potential
    readRelaxation(dict);

    // Value, and on restart the mixed entries
    this->readValueEntry(dict, IOobjectOption::MUST_READ);

    if (this->readMixedEntries(dict))
    {
        // Full restart
    }
    else
    {
        // Start from user entered data. Assume fixedValue.
        refValue() = *this;
        refGrad() = Zero;
        valueFraction() = 1.0;
    }

// This blocks (crashes) with more than two worlds!
//
///    // Store patch value as initial guess when running in database mode
///    mappedPatchFieldBase<scalar>::initRetrieveField
///    (
///        this->internalField().name(),
///        *this
///    );
///    mappedPatchFieldBase<scalar>::initRetrieveField
///    (
///        this->internalField().name() + "_weights",
///        this->patch().deltaCoeffs()
///    );
}


electricallyCoupledMixedFvPatchScalarField::
electricallyCoupledMixedFvPatchScalarField
(
    const electricallyCoupledMixedFvPatchScalarField& wtcsf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    mixedFvPatchScalarField(wtcsf, iF),
    mappedPatchBase(wtcsf.patch().patch(), wtcsf),
    mappedPatchFieldBase<scalar>
    (
        wtcsf.ownSampling_
      ? static_cast<const mappedPatchBase&>(*this)
      : mappedPatchFieldBase<scalar>::mapper(patch(), iF),
        *this,
        wtcsf
    ),
    PotnbrName_(wtcsf.PotnbrName_),
    ownSampling_(wtcsf.ownSampling_)
{
    copyRelaxation(wtcsf);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void electricallyCoupledMixedFvPatchScalarField::autoMap
(
    const fvPatchFieldMapper& mapper
)
{
    mixedFvPatchScalarField::autoMap(mapper);

    if (ownSampling_)
    {
        mappedPatchBase::clearOut();
    }

    // The relaxation state belongs to the old faces
    resetRelaxation();
}


void electricallyCoupledMixedFvPatchScalarField::rmap
(
    const fvPatchField<scalar>& ptf,
    const labelList& addr
)
{
    mixedFvPatchScalarField::rmap(ptf, addr);

    if (ownSampling_)
    {
        mappedPatchBase::clearOut();
    }

    // The relaxation state belongs to the old faces
    resetRelaxation();
}

void electricallyCoupledMixedFvPatchScalarField::restartRelaxation()
{
    if (!relaxed())
    {
        return;
    }

    if (reuseSteps_ > 0)
    {
        // As resetRelaxation(), but the columns are kept: the next update
        // starts a new sequence and ages them
        relaxedPot_.clear();
        prevResidual_.clear();
        hasPrevResidual_ = false;
        timeIndex_ = -1;
        nbrEventNo_ = -1;
        prevNbrPot_.clear();
        nUpdates_ = 0;
        couplingResidual_ = GREAT;
    }
    else
    {
        resetRelaxation();
    }
}


// Method to retrieve sigma, expand as needed
Foam::tmp<Foam::scalarField>
Foam::compressible::electricallyCoupledMixedFvPatchScalarField::sigma() const
{
    const fvMesh& mesh = patch().boundaryMesh().mesh();
    const volScalarField& ownSigma = mesh.lookupObject<volScalarField>("sigma");
    const scalarField& mySigma = ownSigma.boundaryField()[patch().index()];
    return mySigma;
}


void electricallyCoupledMixedFvPatchScalarField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    // Since we're inside initEvaluate/evaluate there might be processor
    // comms underway. Change the tag we use.
    const int oldTag = UPstream::incrMsgType();

    // Get the coupling information: the own sampling data of the field
    // entry, or else the mappedPatchBase of the patch (selected on
    // construction)
    const mappedPatchBase& mpp = mappedPatchFieldBase<scalar>::mapper_;

    scalarField mySigDelta = this->sigma()*patch().deltaCoeffs();

    scalarField nbrIntFld;
    scalarField nbrSigDelta;

    // Event number of the neighbour field, -1 if it cannot be looked up
    label nbrEventNo = -1;

    if (mpp.sameWorld())
    {
        // Same world so lookup
        const auto& nbrMesh = refCast<const fvMesh>(mpp.sampleMesh());
        const label nbrPatchID = mpp.samplePolyPatch().index();
        const auto& nbrPatch = nbrMesh.boundary()[nbrPatchID];

        const electricallyCoupledMixedFvPatchScalarField&
        nbrField =
        refCast
        <
        const electricallyCoupledMixedFvPatchScalarField
        >
        (
            nbrPatch.lookupPatchField<volScalarField>(PotnbrName_)
        );

        // Swap to obtain full local values of neighbour K*delta
        nbrIntFld = nbrField.patchInternalField();
        nbrSigDelta = nbrField.sigma()*nbrPatch.deltaCoeffs();
        nbrEventNo = nbrField.internalField().eventNo();

        if (relaxed())
        {
            // The event number tells the neighbour's solves apart only if
            // the neighbour is another field (not a baffle in this region)
            if (&nbrField.internalField() == &this->internalField())
            {
                FatalErrorInFunction
                    << "Patch " << patch().name() << " of field "
                    << internalField().name() << " couples to the same field"
                    << " (patch " << nbrPatch.name() << "): the relaxation"
                    << " needs the neighbour in another region. Remove the"
                    << " relaxation entry." << exit(FatalError);
            }

            // freeLevel and reuseSteps: is the potential level free? Checked
            // once, against the conditions of both fields
            if (!levelChecked_ && (freeLevel_ || reuseSteps_ > 0))
            {
                checkLevel(nbrMesh);
            }

            if (nbrField.relaxed() && !warnedBothSides_)
            {
                WarningInFunction
                    << "Both sides of the interface between patch "
                    << patch().name() << " of region "
                    << patch().boundaryMesh().mesh().name() << " and patch "
                    << nbrPatch.name() << " of region " << nbrMesh.name()
                    << " relax the potential they receive. The relaxation"
                    << " is meant for the fluid side only." << endl;
                warnedBothSides_ = true;
            }
        }
    }
    else
    {
        // Different world so use my region,patch. Distribution below will
        // do the reordering.
        nbrIntFld = patchInternalField();
        nbrSigDelta = mySigDelta;

        if (freeLevel_ && !levelChecked_)
        {
            FatalErrorInFunction
                << "Patch " << patch().name() << " of field "
                << internalField().name() << ": freeLevel needs the"
                << " neighbour region in the same world" << exit(FatalError);
        }
    }
    // Qualified: mappedPatchBase also has a distribute()
    mappedPatchFieldBase<scalar>::distribute
    (
        this->internalField().name() + "_value",
        nbrIntFld
    );
    mappedPatchFieldBase<scalar>::distribute
    (
        this->internalField().name() + "_weights",
        nbrSigDelta
    );

    //    specify gradient and potential such that the equations are the
    //    same on both sides. This leads to the choice of
    //    - refGradient = zero gradient
    //    - refValue = neighbour value
    //    - mixFraction = nbrSigDelta / (nbrSigDelta + mySigDelta())

    if (relaxation_ == relaxationType::none)
    {
        this->refValue() = nbrIntFld;
    }
    else if (freeLevel_)
    {
        // Weights of the potential level: the face conductances of the
        // exchange, K |S| with K = (sigma delta)(sigma delta)_nbr
        // /((sigma delta) + (sigma delta)_nbr), the two half cells in series
        this->refValue() = relaxedNbrPot
        (
            nbrIntFld,
            nbrEventNo,
            patch().magSf()*mySigDelta*nbrSigDelta/(mySigDelta + nbrSigDelta)
        );
    }
    else
    {
        this->refValue() = relaxedNbrPot(nbrIntFld, nbrEventNo, scalarField());
    }
    this->refGrad() = Zero;
    this->valueFraction() = nbrSigDelta/(nbrSigDelta + mySigDelta);

    mixedFvPatchScalarField::updateCoeffs();

    if (debug)
    {
        scalar I = gSum(this->sigma()*patch().magSf()*snGrad());

        auto limits = gMinMax(*this);
        auto avg = gAverage(*this);

        Info<< patch().boundaryMesh().mesh().name() << ':'
            << patch().name() << ':'
            << this->internalField().name() << " <- "
            << mpp.sampleRegion() << ':'
            << mpp.samplePatch() << ':'
            << this->internalField().name() << " :"
            << " Total current:" << I
            << " wallpotential "
            << " min:" << limits.min()
            << " max:" << limits.max()
            << " avg:" << avg
            << endl;
    }

    UPstream::msgType(oldTag);  // Restore tag
}


void electricallyCoupledMixedFvPatchScalarField::write
(
    Ostream& os
) const
{
    mixedFvPatchField<scalar>::write(os);
    os.writeEntry("Potnbr", PotnbrName_);

    // Only with relaxation: without it the entry is as before
    if (relaxation_ != relaxationType::none)
    {
        os.writeEntry("relaxation", relaxationTypeNames_[relaxation_]);
        os.writeEntry("initialRelaxation", initialRelaxation_);
        os.writeEntry("maxColumns", maxColumns_);
        os.writeEntry("filterTolerance", filterTolerance_);
        if (reuseSteps_ > 0)
        {
            os.writeEntry("reuseSteps", reuseSteps_);
        }
        if (freeLevel_)
        {
            os.writeEntry("freeLevel", Switch::name(freeLevel_));
        }
    }

    // Only own sampling data: the entries select it again on restart
    if (ownSampling_)
    {
        mappedPatchBase::write(os);
    }

    mappedPatchFieldBase<scalar>::write(os);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

makePatchTypeField
(
    fvPatchScalarField,
    electricallyCoupledMixedFvPatchScalarField
);


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace compressible
} // End namespace Foam


// ************************************************************************* //
