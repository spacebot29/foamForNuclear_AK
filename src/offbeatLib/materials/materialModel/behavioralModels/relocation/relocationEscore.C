/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2013 OpenFOAM Foundation
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "relocationEscore.H"
#include "addToRunTimeSelectionTable.H"
#include "zeroGradientFvPatchField.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(relocationEscore, 0);
    addToRunTimeSelectionTable(relocationModel, relocationEscore, dictionary);

    const char* relocationEscore::group_ =
        ("behavioralModels::relocation::UO2Escore");

    defineParameter(relocationEscore, F_epsilonRelocation_,
        "F_epsilonRelocation", (dimless), 1.0);

    defineParameter(relocationEscore, delta_epsilonRelocation_,
        "delta_epsilonRelocation", (dimless), 0.0);
}

// * * * * * * * * * * * * * Static Member Functions * * * * * * * * * * * * //


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //


// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::relocationEscore::relocationEscore
(
    const fvMesh& mesh,
    const dictionary& dict,
    const dictionary& baseDict
)
:
    relocationModel(mesh, dict, baseDict),
    burnupName_(dict.lookupOrDefault<word>("burnupName", "Bu" )),
    heatSourceName_(dict.lookupOrDefault<word>("heatSourceName", "Q" )),
    gapWidthName_(dict.lookupOrDefault<word>("gapWidthName", "gapWidth" )),
    outerPatchID_(0),
    gapWidth_(nullptr),
    mapper_(nullptr),
    GapCold_(0),
    DiamCold_(0),
    recFrac_(dict.lookupOrDefault<scalar>("recoveryFraction", 0.0)),
    relaxRecovery_(dict.lookupOrDefault<scalar>("relaxRecovery", 1.0)),
    stopAtGapClosure_(dict.lookupOrDefault<Switch>("stopAtGapClosure", false))
{
    dict.lookup("GapCold") >> GapCold_;
    dict.lookup("DiamCold") >> DiamCold_;

    word outerPatch(dict.lookup("outerPatch"));
    outerPatchID_ = mesh_.boundaryMesh().findPatchID(outerPatch);

    if (outerPatchID_ == -1)
    {
        FatalIOErrorInFunction(dict.lookup("outerPatch"))
            << "Specified patch " << outerPatch << " not found."
            << abort(FatalIOError);
    }
}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::relocationEscore::~relocationEscore()
{}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::relocationEscore::correct
(
    const scalarField& T,
    const labelList& addr
)
{
    // Check which F and delta should be used
    const dimensionedScalar& F_relocation =
    isInUserParameters(this->group(), "F_epsilonRelocation") ?
    this->F_epsilonRelocation() :
    relocationModel::F_epsilonRelocation();

    const dimensionedScalar& F_relocationRecovery =
    isInUserParameters(this->group(), "F_epsilonRelocationRecovery") ?
    this->F_epsilonRelocationRecovery() :
    relocationModel::F_epsilonRelocationRecovery();

    const dimensionedScalar& delta_relocation =
    isInUserParameters(this->group(), "delta_epsilonRelocation") ?
    this->delta_epsilonRelocation() :
    relocationModel::delta_epsilonRelocation();

    const dimensionedScalar& delta_relocationRecovery =
    isInUserParameters(this->group(), "delta_epsilonRelocationRecovery") ?
    this->delta_epsilonRelocationRecovery() :
    relocationModel::delta_epsilonRelocationRecovery();

    epsilonRelocation_.storeOldTimes();
    epsilonRecoveredRelocation_.storeOldTimes();

    // Correct only when Q, Bu and gWidth are properly initialized
    if
    (
        mesh_.foundObject<volScalarField>(heatSourceName_) and
        mesh_.foundObject<volScalarField>(burnupName_) and
        mesh_.foundObject<volScalarField>(gapWidthName_)and
        mesh_.foundObject<sliceMapper>("sliceMapper")
    )
    {
        if( gapWidth_ == nullptr )
        {
            gapWidth_ = &mesh_.lookupObject<volScalarField>(gapWidthName_);
        }

        if(mapper_ == nullptr)
        {
            mapper_ = &mesh_.lookupObject<sliceMapper>("sliceMapper");
        }

        scalar nSlices(mapper_->nSlices());
        if(nSlices<=0)
        {
            FatalErrorInFunction()
            << "Number of slices cannot be less than 1." << nl
            << "Check that a sliceMapper different than \"none\" is used "
            << "or check the slice definition."
            << abort(FatalError);
        }

        // Take const references to heat source and burnup fields. Burnup's
        // old-time value (start of this actual time step, stable across
        // outer-loop iterations) is what makes the ESCORE strain increment
        // well-defined -- see relocationEscore.H for the incremental scheme.
        const volScalarField& Q = mesh_.lookupObject<volScalarField>(heatSourceName_);
        const volScalarField& Bu = mesh_.lookupObject<volScalarField>(burnupName_);

        // Calculate the slice-average values of Bu (current + old-time) and Q
        const scalarField& Q_1D(mapper_->sliceAverage(Q));
        const scalarField& Bu_1D(mapper_->sliceAverage(Bu));
        const scalarField& BuOld_1D(mapper_->sliceAverage(Bu.oldTime()));

        scalarField gWidth_1D(nSlices, 0.0);

        const scalarField& Vi = mesh_.V();

        const fvPatchScalarField& gapWidthP =
        gapWidth_->boundaryField()[outerPatchID_];

        // NOTE: the following loop is not optimal as each material model
        // will calculate averages for every slice in the fuel.
        // (only a problem for simulation with multiple fuel materials)
        const PtrList<labelList>& sliceAddrList(mapper_->sliceAddrList());
        const List<bool>& isFuelList(mapper_->isFuel());

        forAll(sliceAddrList, i)
        {
            if(isFuelList[i])
            {
                const labelList& sliceAddr = sliceAddrList[i];

                scalarField sliceV(Vi, sliceAddr);

                List<cell> sliceCells(mesh_.cells(), sliceAddr);
                scalarField sliceGapWidth(sliceAddr.size(), 0.0);

                scalar minGapWidth(GREAT);

                forAll(sliceCells, j)
                {
                    const cell c(sliceCells[j]);

                    forAll(c, faceI)
                    {
                        const label patchID =
                        mesh_.boundaryMesh().whichPatch(c[faceI]);

                        if (patchID == outerPatchID_)
                        {
                            const label faceID =
                            mesh_.boundaryMesh()[outerPatchID_].whichFace(c[faceI]);

                            if (gapWidthP[faceID] < minGapWidth)
                            {
                                minGapWidth = gapWidthP[faceID];
                            }
                        }
                    }

                }

                gWidth_1D[i] = minGapWidth;
            }
        }

        reduce(gWidth_1D, minOp<scalarField>());

        const scalarField& sliceIDs(mapper_->sliceID().internalField());

        // Reference to relocation, old time relocation and recovered relocation
        scalarField& rel = epsilonRelocation_.ref();
        const scalarField& relOld = epsilonRelocation_.oldTime().internalField();
        scalarField& relRecover = epsilonRecoveredRelocation_.ref();
        const scalarField& relRecoverOld = epsilonRecoveredRelocation_.oldTime().internalField();

        forAll(addr, addrI)
        {
            const label cellI = addr[addrI];
            const label sliceID = sliceIDs[cellI];

            // ESCORE strain is incremental: evaluate the correlation at the
            // current and previous (old-time) burnup, holding power/geometry
            // fixed, and add only the (non-negative, since Bu is
            // non-decreasing) marginal contribution to the running total.
            scalar strainAtCurrentBu = escoreStrain
                                        (
                                            Q_1D[sliceID],
                                            GapCold_,
                                            DiamCold_,
                                            Bu_1D[sliceID]
                                        );

            scalar strainAtPreviousBu = escoreStrain
                                        (
                                            Q_1D[sliceID],
                                            GapCold_,
                                            DiamCold_,
                                            BuOld_1D[sliceID]
                                        );

            scalar increment = max(strainAtCurrentBu - strainAtPreviousBu, 0.0);

            scalar newRelocation = strainAtCurrentBu;

            // Perturb epsilon Relocation for sensitivity analysis
            newRelocation = newRelocation * F_relocation.value()
                        + delta_relocation.value();

            scalar relocation = max(relOld[cellI], newRelocation);

            // Grow only up to closing the current gap; none while closed
            if (stopAtGapClosure_)
            {
                relocation = max
                (
                    relOld[cellI],
                    min(relocation, rel[cellI] + 2.0*gWidth_1D[sliceID]/DiamCold_)
                );
            }

            // Surface penetration
            scalar penetration =
                ((-gWidth_1D[sliceID] + relRecover[cellI]*DiamCold_/2.0)  > SMALL) ?
                (-gWidth_1D[sliceID] + relRecover[cellI]*DiamCold_/2.0) : 0;

            {
                // Compute relocation recovery as a fraction of relocation
                scalar newRelRecover = relocation*(recFrac_);

                // Perturb epsilon Relocation for sensitivity analysis
                newRelRecover = newRelRecover * F_relocationRecovery.value()
                            + delta_relocationRecovery.value();

                // Relocation is recovered as much as possible to prevent penetration.
                // If there is no penetration, there is no recovery
                newRelRecover = min
                (
                    newRelRecover,
                    2/DiamCold_*penetration + relRecoverOld[cellI]
                );

                // Relax relocation recovery
                relRecover[cellI] = relaxRecovery_* newRelRecover
                                + (1 - relaxRecovery_)*relRecover[cellI];

                rel[cellI] =
                max
                (
                    relocation*(1 - recFrac_),
                    (relocation - relRecover[cellI])
                );

            }

        }
    }
}


Foam::scalar Foam::relocationEscore::escoreStrain
(
        double Q,
        double Gap,
        double D,
        double Bu
) const
{
    // OFFBEAT's Bu field is natively in MWd/MT(oxide). ESCORE (per the BISON
    // manual) wants MWd/MTU (uranium-metal basis). Same oxide->U mass-basis
    // conversion factor used by relocationFrapcon.C's setRelocation().
    const scalar BuMTU = Bu / 0.881;

    if (BuMTU <= 0.0)
    {
        return 0.0;
    }

    // Q [W/m^3] -> linear heat rate over the cold pellet cross-section
    // [W/m] -> pellet average LHGR in kW/ft (ESCORE's native unit for q').
    // 1 m = 3.280839895 ft.
    const scalar QLinear_Wm =
        Q * constant::mathematical::pi * pow(D/2.0, 2.0);
    const scalar qPrime_kWft = (QLinear_Wm / 1000.0) / 3.280839895;

    scalar Qfunc(0.0);
    if (qPrime_kWft <= 6.0)
    {
        Qfunc = 0.0;
    }
    else if (qPrime_kWft <= 14.0)
    {
        Qfunc = Foam::cbrt(qPrime_kWft - 6.0);
    }
    else
    {
        Qfunc = (qPrime_kWft - 10.0)/2.0;
    }

    if (Qfunc <= 0.0)
    {
        return 0.0;
    }

    // ESCORE correlation uses inches for Do (cold pellet diameter) and
    // Gt (cold diametral gap). 1 m = 39.37007874 in.
    const scalar metersToInches = 39.37007874;
    const scalar Do = D * metersToInches;
    const scalar Gt = Gap * metersToInches;

    return
        0.80 * Qfunc * (Gt/Do) * (0.005*pow(BuMTU, 0.3) - 0.20*Do + 0.3);
}


// ************************************************************************* //
