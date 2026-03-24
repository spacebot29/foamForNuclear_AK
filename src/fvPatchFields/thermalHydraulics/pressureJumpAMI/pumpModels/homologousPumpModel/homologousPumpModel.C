/*---------------------------------------------------------------------------*\
|       ______          _   __           ______                               |
|      / ____/  ___    / | / /          / ____/  ____   ____ _   ____ ___     |
|     / / __   / _ \  /  |/ /  ______  / /_     / __ \ / __ `/  / __ `__ \    |
|    / /_/ /  /  __/ / /|  /  /_____/ / __/    / /_/ // /_/ /  / / / / / /    |
|    \____/   \___/ /_/ |_/          /_/       \____/ \__,_/  /_/ /_/ /_/     |
|    Copyright (C) 2015 - 2022 EPFL                                           |
|                                                                             |
|    Built on OpenFOAM v2506                                                  |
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

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "homologousPumpModel.H"
#include "fvMesh.H"
#include "volFields.H"
#include "InterpolateTableGF.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(homologousPumpModel, 0);
    addToRunTimeSelectionTable(pumpModel, homologousPumpModel, dictionary);
}

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::homologousPumpModel::parseTable
(
    const dictionary& dict,
    const word& keyword,
    scalarField& xVals,
    scalarField& yVals
)
{
    const List<Tuple2<scalar,scalar>> raw
    (
        dict.get<List<Tuple2<scalar,scalar>>>(keyword)
    );
    xVals.setSize(raw.size());
    yVals.setSize(raw.size());
    forAll(raw, i)
    {
        xVals[i] = raw[i].first();
        yVals[i] = raw[i].second();
    }
}


Foam::scalar Foam::homologousPumpModel::interpolateCurve
(
    const scalarField& xVals,
    const scalarField& yVals,
    scalar x
)
{
    InterpolateTableGF<scalarField, scalar, scalar> table
    (
        xVals,
        yVals,
        InterpolateTableBaseGF::LINEAR,
        InterpolateTableBaseGF::FIXED
    );
    return table(x);
}


Foam::scalar Foam::homologousPumpModel::evaluateHead
(
    const scalarField headX[4],
    const scalarField headY[4],
    scalar q_norm,
    scalar omega_norm
)
{
    // Both near zero: pump is stopped and no flow
    if (mag(omega_norm) < SMALL && mag(q_norm) < SMALL)
    {
        return 0;
    }

    if (mag(omega_norm) > SMALL)
    {
        const scalar ratio = mag(q_norm / omega_norm);

        if (ratio <= 1.0)
        {
            // Segment 1 (omega > 0) or 4 (omega < 0)
            //   x = q/omega  in [-1, 1],  y = h/omega^2
            const label seg = (omega_norm > 0) ? 0 : 3;
            const scalar x = q_norm / omega_norm;
            const scalar hOverOmega2 =
                interpolateCurve(headX[seg], headY[seg], x);
            return hOverOmega2 * sqr(omega_norm);
        }
    }

    // Segment 2 (q > 0) or 3 (q < 0)
    //   x = omega/q  in [-1, 1],  y = h/q^2
    if (mag(q_norm) > SMALL)
    {
        const label seg = (q_norm > 0) ? 1 : 2;
        const scalar x = omega_norm / q_norm;
        const scalar hOverQ2 =
            interpolateCurve(headX[seg], headY[seg], x);
        return hOverQ2 * sqr(q_norm);
    }

    return 0;
}


Foam::scalar Foam::homologousPumpModel::evaluateHead
(
    scalar q_norm,
    scalar omega_norm
) const
{
    return evaluateHead(headX_, headY_, q_norm, omega_norm);
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::homologousPumpModel::homologousPumpModel
(
    const fvPatch& patch,
    const dictionary& dict
)
:
    pumpModel(patch, dict),
    QR_(dict.get<scalar>("QR")),
    HR_(dict.get<scalar>("HR")),
    omegaR_(dict.get<scalar>("omegaR")),
    omega_(dict.get<scalar>("omega0")),
    speedTable_(nullptr),
    tripModel_(nullptr),
    tripped_(false),
    inertia_(nullptr),
    lastQ_norm_(0)
{
    if (dict.found("speedTable"))
    {
        speedTable_ =
            Function1<scalar>::New
            (
                "speedTable",
                dict,
                &patch.boundaryMesh().mesh()
            );
    }

    const wordList segNames{"seg1Head", "seg2Head", "seg3Head", "seg4Head"};
    forAll(segNames, s)
    {
        parseTable(dict, segNames[s], headX_[s], headY_[s]);
    }

    if (dict.found("trip"))
    {
        const dictionary& tripDict = dict.subDict("trip");

        tripModel_ = pumpTripModel::New
        (
            patch_.boundaryMesh().mesh(),
            tripDict
        );

        if (tripDict.found("inertia"))
        {
            inertia_.reset
            (
                new pumpInertiaModel
                (
                    tripDict.subDict("inertia"),
                    omegaR_,
                    QR_
                )
            );
        }
    }
}


Foam::homologousPumpModel::homologousPumpModel
(
    const homologousPumpModel& other
)
:
    pumpModel(other),
    QR_(other.QR_),
    HR_(other.HR_),
    omegaR_(other.omegaR_),
    omega_(other.omega_),
    speedTable_(nullptr),   // Function1 is not copyable; re-build if needed
    tripModel_(nullptr),
    tripped_(other.tripped_),
    inertia_(nullptr),
    lastQ_norm_(other.lastQ_norm_)
{
    for (int s = 0; s < 4; ++s)
    {
        headX_[s] = other.headX_[s];
        headY_[s] = other.headY_[s];
    }

    if (other.tripModel_.valid())
    {
        tripModel_ = other.tripModel_->clone();
    }

    if (other.inertia_.valid())
    {
        inertia_.reset(new pumpInertiaModel(*other.inertia_));
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::scalar Foam::homologousPumpModel::pumpHead
(
    scalar volFlow,
    scalar rhoMean,
    scalar magG
)
{
    // Dimensionless flow and speed (alphaPhi is already volumetric [m3/s])
    const scalar q_norm  = volFlow / QR_;
    const scalar omega_norm = omega_ / omegaR_;

    lastQ_norm_ = q_norm;

    const scalar h = evaluateHead(q_norm, omega_norm);

    // Dimensional pressure rise [Pa]
    return h * HR_ * rhoMean * magG;
}


void Foam::homologousPumpModel::correct(scalar dt)
{
    const fvMesh& mesh = patch_.boundaryMesh().mesh();
    const scalar t = mesh.time().value();

    if (speedTable_.valid())
    {
        omega_ = speedTable_->value(t);
    }
    else if (tripModel_.valid())
    {
        // Check trip condition — latch once fired
        if (!tripped_)
        {
            tripped_ = tripModel_->isTripped(t);
            if (tripped_)
            {
                Info<< "Pump tripped at t = " << t << " s" << endl;
            }
        }

        if (tripped_)
        {
            if (inertia_.valid())
            {
                const label timeIndex = mesh.time().timeIndex();
                const scalarField& rhoField =
                    patch_.lookupPatchField<volScalarField, scalar>("thermo:rho");
                const scalar rhoMean = gAverage(rhoField);

                inertia_->integrate(dt, omega_, lastQ_norm_, rhoMean, timeIndex);
            }
            else
            {
                omega_ = 0;
            }
        }
    }
    // else: omega_ stays constant at omega0
}


void Foam::homologousPumpModel::write(Ostream& os) const
{
    os.writeEntry("type", type());
    os.writeEntry("QR",     QR_);
    os.writeEntry("HR",     HR_);
    os.writeEntry("omegaR", omegaR_);
    os.writeEntry("omega0", omega_);

    if (speedTable_.valid())
    {
        speedTable_->writeData(os);
    }

    const wordList segNames{"seg1Head", "seg2Head", "seg3Head", "seg4Head"};
    forAll(segNames, s)
    {
        List<Tuple2<scalar,scalar>> raw(headX_[s].size());
        forAll(raw, i)
        {
            raw[i] = Tuple2<scalar,scalar>(headX_[s][i], headY_[s][i]);
        }
        os.writeEntry(segNames[s], raw);
    }

    if (tripModel_.valid())
    {
        os.beginBlock("trip");
        tripModel_->write(os);
        if (inertia_.valid())
        {
            inertia_->write(os);
        }
        os.endBlock();
    }
}

// ************************************************************************* //
